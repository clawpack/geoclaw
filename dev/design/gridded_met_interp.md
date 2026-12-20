# Gridded met forcing — spatial interpolation fix

*Status: **PR 1 (bilinear fix, `spatial_interp` switch, `set_storm` axis
checks) implemented and verified; PR 2 implemented, passing all tests,
reproducing PR 1 bit for bit and removing the data-grid cost; review
pending**. Branch `met-interp-bilinear` (2026-12-20); upstream PR not yet
opened.*

The mathematics, floating-point requirements and pseudocode for PR 1 (and the
constraints they place on PR 2) are in
[`gridded_met_interp_theory.md`](gridded_met_interp_theory.md). This doc keeps
the plan, decisions and progress.

Two problems in `src/2d/shallow/surge/gridded_met_forcing_module.f90`, fixed in
two PRs:

* **PR 1, correctness.** `spatial_interp` interpolates over a 2Δ stencil, so it
  smooths every gridded field (OWI ASCII and netCDF alike).
* **PR 2, performance.** Each cell runs an O(N) search over the coordinate
  axes, and each patch re-interpolates the whole met field in time.

PR 1 changes results. PR 2 must not change them beyond round-off relative to
PR 1. This is numerical-core code (it builds the forcing aux arrays), so the
maintainer implements the interpolation itself. This doc records the decisions
and how each PR is verified.

## Problem

### Correctness: the stencil spans 2Δ

`spatial_interp` (l.1002) picks its bracketing nodes by calling
`find_nearest(x − Δx)` and `find_nearest(x + Δx)` (and the same in y), where
`find_nearest` (l.1069) returns the node closest to its argument. For a uniform
axis with nodes `x_n = x_1 + (n−1)Δ`:

| x | nearest(x − Δ) | nearest(x + Δ) | span |
|---|---|---|---|
| `x_n` | `n−1` | `n+1` | 2Δ |
| `x_n + 0.3Δ` | `n−1` | `n+1` | 2Δ |
| `x_n + 0.6Δ` | `n` | `n+2` | 2Δ |

Away from the axis ends the stencil always spans 2Δ. Consequences:

* Node values are not reproduced. At `x = x_n` the result is
  `(f_{n−1} + f_{n+1})/2`.
* Peaks and troughs are flattened. On a 1-D Gaussian jet (25 m/s, 2° half-width)
  the peak loss is 1.5% at 0.25°, 16% at 1.0° and 24% at 1.5°. In 2-D it is
  worse, and wind stress goes as U².
* The error constant is 4× too large. For bilinear interpolation on spacing
  `(hx, hy)` the standard bound is
  `|f − I f| ≤ (hx²/8)·max|f_xx| + (hy²/8)·max|f_yy|`. The 2Δ stencil acts like
  spacing `2h`, so its bound is `(hx²/2)·max|f_xx| + (hy²/2)·max|f_yy|`.

**What does not distinguish the bug.** Both schemes are exact for linear fields,
and both converge at second order. A linear manufactured field or a
convergence-rate test alone would pass the buggy code. The tests that do
distinguish it are node reproduction and the bilinear error *constant* (see
Verification).

At the axis ends the stencil falls back to 1Δ (e.g. `x ∈ [x_1, x_1 + Δ/2)` gives
nodes 1 and 2), so the error is not even uniform across the domain.

The bug is present in every build since at least `7e66181e` (the PR #767 merge),
including the derecho3 ensemble build.

### Performance

The cost per `set_data_fields` call (from `b4step2` on every step, every patch,
ghost cells included, and from `setaux`) is:

* `interp_time` (l.944) builds three full `N_lon × N_lat` time-interpolated
  arrays, even for a patch that touches a few met cells.
* For each patch cell × 3 fields (u, v, p), `spatial_interp` makes two
  `find_nearest` calls (each a `minloc` over both axes, O(N_lon + N_lat)) and
  four `minval`/`maxval` scans.
* `interp_time` resets `last_storm_index = 2` on every call, so `storm_index`
  does a linear scan from the start of the time axis. It also writes that
  module variable from inside OpenMP threads. This is benign today only because
  every thread uses the same `t`.

The derecho3 wall times fit `T = T₀ + c·(N_lon + N_lat)` (0.25° / 1.0° / 1.5°
forcing → 22.8 / 13.5 / 12.5 min, with T₀ ≈ 10.1 min). That fit suggests the
search accounts for about 55% of the 0.25° runtime. This is an **inference**.
PR 2 has to confirm it with a profiler.

## PR 1 — true bilinear interpolation

**Change.** For each axis, find the cell index `i` with
`lon(i) ≤ x ≤ lon(i+1)`, clamped to `1 ≤ i ≤ N−1`. Use
`wx = (x − lon(i)) / (lon(i+1) − lon(i))`, and the same for y, then

    f ≈ (1−wx)(1−wy) f(i,j) + wx(1−wy) f(i+1,j) + (1−wx)wy f(i,j+1) + wx wy f(i+1,j+1)

Decisions (maintainer):

1. **Bracket search.** Keep it correct for a *non-uniform* monotone axis, using
   either a binary search or a clamped linear search. The netCDF path takes its
   coordinate arrays as written in the file. The current code's
   `storm_dx = lon(2) − lon(1)` silently assumes uniform spacing, and PR 1
   should not carry that assumption forward. The uniform O(1) fast path belongs
   to PR 2.
2. **Out-of-extent branch.** `set_data_fields` only calls `spatial_interp`
   inside `ext` (via `point_in_rectangle`), so the out-of-bounds branch is
   effectively dead. Proposal: replace it with index clamping (constant
   extrapolation). That keeps the function total without changing behavior.
3. **Degenerate axis** (`N = 1`). Today `lon(2) − lon(1)` reads out of bounds.
   Either reject `N < 2` at read time or define the weight as 0. Proposal:
   reject in `set_storm`.
4. **Weights clamped as well as indices** (decided 2026-12-16). Clamping only
   the index gives linear extrapolation; clamping the weights to [0, 1] gives
   constant extrapolation and keeps the discrete maximum principle.
5. **Preconditions checked in `set_storm`** (decided 2026-12-16): N ≥ 2 and
   strictly increasing longitude *and* latitude, after wrap/shift/crop/flip.
   This also turns two silent failures into errors: descending longitude, and
   `lon_wrap = 360` seams (theory doc §5.4).
6. **Exact node reproduction is a maintained property** (decided 2026-12-16),
   including the last node (w = 1). Requirements W1–W3 in the theory doc §4;
   PR 2's fast path must keep the same tie rule.
7. **Legacy switch ships in v5.15.1** (decided 2026-12-16): bilinear default,
   `spatial_interp='legacy'` opt-out that reproduces the old goldens and warns;
   removed in v5.16. Design in the theory doc §5.5.
8. **Implementation shape** (decided 2026-12-16): nested convex evaluation;
   `bracket`/`weight` as module-level `pure` procedures; integer code for the
   switch's data-file line; no Fortran unit-test driver (theory doc §7).
9. **Unchanged.** The crop ramp, ascending-latitude normalization (l.501),
   `x_shift`/`y_shift` and the scaling factors all act outside `spatial_interp`.
   PR 1 must not touch them, and the existing tests pin them.

## PR 2 — performance (results equal to PR 1 to round-off)

Decided 2026-12-18 (maintainer). Items (a)–(d) replace the earlier plan of a
uniform O(1) index and corner-only time interpolation.

1. **Per-patch separable lookups.** x depends only on the column and y only on
   the row. Compute `(ix, wx)` for each column and `(jy, wy)` for each row once
   per patch with PR 1's `bracket`/`weight`, on the same
   `x = xlower + (i-0.5)*dx`, and share them across u, v and p. Bit-for-bit
   equal to PR 1.
2. **(a) No uniform fast path.** With item 1 the binary search runs once per
   row and column (about 20 × 11 comparisons for a 20-wide patch on a
   1440-point axis), which is negligible next to the cell loop. Theory doc A6
   (§5.6) is dropped; revisit only if the profile says otherwise.
3. **(b) Patch-block time interpolation.** Replace the per-call full-field
   `interp_time` with time interpolation of only the data block the patch
   touches, `minval(ix)..maxval(ix)+1` × `minval(jy)..maxval(jy)+1`, into
   local arrays, using the same per-node formula as `interp_time`. Bit-for-bit
   equal to PR 1, thread-safe (no shared state), cost proportional to the
   patch rather than the data grid. It also removes three full-grid automatic
   arrays from the thread stack inside the OpenMP patch loop (`advanc.f`):
   about 25 MB per call for a global 0.25° file, enough to overflow typical
   OpenMP thread stacks.
4. **(c) Stateless time index.** Replace `last_storm_index` and the
   reset-and-scan in `interp_time` with a binary search on `storm%time` using
   the spatial tie rule, `time(k) <= t < time(k+1)`, and the last field held
   after the data ends. Nothing is written to module state from threads. The
   interval chosen is the same as today at every `t` except `t` exactly equal
   to the second data time, where the old code takes the earlier interval with
   weight 1. The update form is not exact at weight 1, so that one time can
   differ by round-off.
5. **(d) Legacy keeps the old flow.** `set_data_fields` dispatches on
   `interp_code` at the top: legacy runs the current loop (full-field
   `interp_time` + `spatial_interp`) unchanged, so `*_legacy.txt` stay
   byte-identical; bilinear runs the new loop.

Algorithm, pseudocode and the exactness argument: theory doc §5.7 (A7).

**Not a numerical decision**: the arithmetic per value is PR 1's. Apart from
the exact-second-data-time case in item 4, PR 2 performs the same operations
on the same operands as PR 1, so it should reproduce PR 1 bit for bit in an
unoptimized build. Optimized builds may contract to FMA differently, so the
PR 1 ↔ PR 2 check is the goldens at RTOL/ATOL; bitwise checks are within one
build (multi-patch, OpenMP; see Verification).

## Verification

### PR 1 (results-changing)

Drive this end to end through the existing gridded harness
(`tests/regression/met_forcing/test_met_forcing_aux.py`, `_build_run_gridded`,
OWI so no netCDF build is needed). Use a **time-constant** field so time
interpolation is exact and only the spatial error is measured. The GeoClaw grid
is 20×20 cells on [−5,5]×[15,25], so cell centers sit at −4.75, −4.25, ….

1. **Node reproduction.** Put met nodes exactly on the cell centers (spacing
   0.5, offset 0.25) with an arbitrary non-polynomial field. The aux values
   must equal the node values to round-off. Current code: fails.
2. **Bilinear error bound.** Use a smooth Gaussian `p` (and `u`, `v`) on met
   grids offset from the cell centers. Assert
   `max err ≤ (hx²/8)·max|f_xx| + (hy²/8)·max|f_yy|`, with second derivatives
   computed analytically. Current code: violates the bound by about 3–3.5×.
   A numpy model of both schemes (Gaussian σ = 1°, met spacing h = 0.8 → 0.1,
   max error at the 20×20 cell centers) gives error/bound of 2.7–3.4 for the
   current code and 0.5–0.86 for true bilinear.
3. **Convergence rate.** Use met spacing h, h/2, h/4 on the same Gaussian.
   The observed rate must be ≈ 2. Together with test 2, the constant must also
   drop by about 4× relative to the current code. The rate alone does not
   distinguish the bug: the model gives about 2 for both schemes. Keep the
   met-node offset a fixed fraction of h relative to the cell centers. If the
   phase shifts with h, the observed bilinear rate is noisy (1.7–2.8 in the
   model).
4. **Pinned behavior.** The crop/ramp, latitude-flip, shift and
   OWI↔netCDF-equivalence tests pass unchanged.
5. **Goldens.** Regenerate `aux_data.txt` and `aux_owi.txt` with
   `GEOCLAW_REGEN=1`, plus the Isaac `owi_ascii` gauges if they move. Record
   the max abs/rel change per field in the PR. `aux_holland80` and
   `aux_willoughby` must not move (they are parametric and do not use this
   path).

Tests 1–3 go in **first** and fail on `main`. That shows they detect the bug.

### PR 2 (behavior-neutral)

Tests go in first and pass on PR 1, which is the reference.

* Every aux golden, including the regenerated ones from PR 1, reproduces to
  the existing `rtol=1e-14, atol=1e-8`, and exactly away from the second data
  time.
* **Multi-patch.** A small `max1d` splits the domain into many patches; aux is
  gathered from every patch (not only `states[0]`) and must equal the
  single-patch result cell by cell. Exercises the patch-block bounds.
* **Non-uniform axes on many patches** (netCDF).
* **Time-varying forcing between data times**, so the block time
  interpolation is checked away from nodes.
* **OpenMP.** An OpenMP build on ≥ 2 threads matches the serial run.
* Before/after profile with `bench_gridded_forcing.py` (data spacings
  0.1°–1.5°), reporting the data-grid-dependent excess and the wall-time
  change. Baseline under Progress. The derecho3 55% inference is checked on
  the legacy column; PR 2 is judged on the bilinear excess at 0.1°.

## Open questions

| # | Question | Recommendation |
|---|---|---|
| 1 | PR 1 and PR 2 as separate PRs, or one PR with two commits? | **Separate.** PR 1 is small and changes results. PR 2 is reviewed as "equal to PR 1 to round-off". |
| 2 | Uniform fast path only, or also a non-uniform fallback? | **Neither: binary search only** (decided 2026-12-18). Per-patch lookups make the search negligible; see PR 2 item (a). |
| 3 | `interp_time`: corner-only, or a per-`t` cache? | **Patch-block** (decided 2026-12-18): time-interpolate only the data block the patch touches. See PR 2 item (b). |
| 4 | Fix `storm_index` / `last_storm_index` here? | **Yes, in PR 2** (decided 2026-12-18): stateless binary search; round-off change only at exactly the second data time. See PR 2 item (c). |
| 5 | Announce the regression-data change upstream? | **Yes, done:** `dev/release_notes/v5.15.1.md`. |
| 6 | How much of the ETC "resolution sensitivity" survives? | Out of scope. It is tracked in the ETC project and re-run after PR 1 and PR 2. |

## Follow-ups (out of scope here)

- A Python "as-applied" evaluator (`GriddedMetForcing.evaluate`) for
  reproducibility. It was deliberately **not** used as the oracle for the PR 1
  tests. Parked with M1 in `met_wind_field_generator.md`.

## Progress

- [x] Design reviewed (this doc).
- [x] PR 1 verification tests (fail on `main`), in
  `tests/regression/met_forcing/test_met_forcing_aux.py` (`test_gridded_interp_*`).
  Measured on `main` @ `411b1c97`:
  - **Node test:** the aux values equal the neighbor average,
    `f·cos(kₓh)·cos(k_y h)` (0.717 for wind_u, 0.825 for the pressure anomaly).
  - **Bound test:** the error is 2.72×, 3.44× and 3.54× the bilinear bound at
    h = 1, ½ and ¼.
  - **Convergence test:** the rate is 1.66, then 1.96. The test fails only on
    the pre-asymptotic coarse pair.
  - **What PR 1 should give** (numpy model of true bilinear): about 0.70–0.72
    of the bound, and rates of 1.97 and 2.00.
- [x] Rebased onto `main` @ `a419e353`; tests re-verified (2026-12-16).
- [x] Theory, floating-point requirements and algorithms
  (`gridded_met_interp_theory.md`), for review.
- [x] Extra tests from the theory doc §6 (2026-12-16), all red on `main` for
  the intended reason: last-node (w = 1), non-uniform netCDF axes, maximum
  principle, `set_storm` preconditions (3 cases), legacy switch (Python
  setting + `*_legacy.txt` goldens). Finding: on `main`, non-uniform axes and
  a one-node crop give NaN forcing and a NaN abort that exits 0.
- [x] PR 1 implementation (maintainer, 2026-12-18): `bracket`, `weight` and
  the nested bilinear branch of `spatial_interp`, in working precision
  `wp = real64` from `iso_fortran_env` (plain `integer` indices). Measured:
  error / bound = 0.700, 0.717, 0.716 at h = 1, 1/2, 1/4 and rates 1.965,
  2.002 for all three aux components, matching the prediction above.
- [x] `set_storm` preconditions (theory doc A4, 2026-12-18): `check_axes`
  after the lat flip; N >= 2 and strictly increasing axes, `lon_wrap`
  named when it is 360, `stop 1` on failure. All four `set_storm` tests
  pass; 22 of 24 in `test_met_forcing_aux.py` pass, the remaining two
  being the bilinear goldens awaiting regeneration.
- [ ] Unsupported-layout visibility (theory doc §1.6).
  - [x] Python checks at write time (2026-12-20, branch `met-layout-checks`
    on top of `met-interp-bilinear`): netCDF in `MetInspector`
    (curvilinear, unstructured/reduced, rotated pole, staggered message, A4
    axis conditions), OWI in `write_owi` (1-D increasing uniform axes, field
    shapes). Tests: `tests/netcdf/test_met_layouts.py` (15),
    `test_write_owi_*` in `tests/test_met_objects.py` (7); each layout was red
    before the change. `test_set_storm_rejects_descending_longitude` now
    checks the Python rejection and, with it switched off, the Fortran
    backstop.
  - [ ] User-docs table (`met_forcing_docs_plan.md` item B, `clawpack/doc`).
- [x] Legacy switch plumbing (2026-12-17): `GriddedMetForcing.spatial_interp`
  (`'bilinear'` | `'legacy'`, `FutureWarning` on write), `Storm` delegate,
  descriptor line after `y_shift`, `interp_code` read and checked in
  `set_storm` (`stop 1` on an unknown code), dispatch in `spatial_interp`.
  Characterization descriptors regenerated (one added line each). Both
  `*_legacy.txt` goldens reproduced exactly; `test_spatial_interp_setting`
  passes.
- [x] PR 1 goldens regenerated (2026-12-18, on `1ec8cc9a`): only `aux_owi.txt`
  and `aux_data.txt` change; the `*_legacy`, Holland and Willoughby goldens are
  byte-identical. 24/24 tests in `test_met_forcing_aux.py` pass. Change, per
  forced frame (3 h and 6 h, 400 cells; frame 0 is ambient in both):

  | field | peak, old -> new | max abs change | RMS change |
  |---|---|---|---|
  | wind_u, wind_v | 15.0 -> 16.3 m/s (+8.3%) | 1.6 m/s | 0.36 m/s |
  | pressure anomaly | 5450 -> 5785 Pa (+6.1%) | 337 Pa | 63 Pa |

  Every forced cell changes. Peaks rise because the old 2Δ stencil averaged
  them with their neighbours; OWI and netCDF give the same numbers.
- [x] PR 2 plan decided (2026-12-18): items (a)–(d) above.
- [x] PR 2 tests (2026-12-18, on `d28a585f`), all green on PR 1, which is the
  reference: `test_gridded_multipatch_matches_single_{owi,netcdf}` and
  `test_legacy_multipatch_matches_single_owi` (`max1d = 6`, 100 patches of 2×2 cells, exact
  equality with one patch); `test_gridded_interp_nonuniform_axes[patches]`;
  `test_gridded_openmp_matches_serial` (OpenMP build, 4 threads vs 1, exact,
  plus the serial run against `aux_owi.txt`). Aux is now gathered from every
  level-1 patch (`_level1_aux`), not only `states[0]`. Time interpolation
  between data times is covered by these and the goldens: `b4step2` sets the
  forcing at the start of each step, so frames 1 and 2 hold aux from the
  start of the last step before the output time, between data times.
- [x] PR 1 baseline profile (2026-12-18, PR 1 Fortran at `0f4b09b6`, Apple
  M5, gfortran 16.2, serial, no `-O` flags):
  `tests/regression/met_forcing/bench_gridded_forcing.py`, 200×200 cells
  (0.05°), `max1d = 40`, 6 h, moving-vortex OWI data over 70°×40°. Runs are
  interleaved (each of 3 passes visits every case in a shuffled order) and the
  best of 3 is kept. Two independent runs (seeds 0 and 1):

  | data spacing | N_lon + N_lat | bilinear (PR 1), run 1 / run 2 | legacy, run 1 / run 2 |
  |---|---|---|---|
  | 0.1° | 701 + 401 | 19.87 / 19.89 s | — |
  | 0.125° | 561 + 321 | 17.26 / 17.26 s | — |
  | 0.25° | 281 + 161 | 13.44 / 13.57 s | 45.67 / 44.44 s |
  | 0.5° | 141 + 81 | 12.29 / 12.35 s | 27.13 / 27.49 s |
  | 1.0° | 71 + 41 | 11.97 / 11.96 s | 18.77 / 19.33 s |
  | 1.5° | 48 + 28 | 11.83 / 11.82 s | 16.40 / 16.37 s |

  Spread over the 3 passes is ≤ 0.6 s for bilinear and ≤ 1.05 s for legacy.

  * **Legacy** fits T₀ + c·(N_lon + N_lat) (RMS residual 0.39 / 0.10 s, vs
    1.6 / 1.8 s for N_lon·N_lat): the per-cell search. Its data-grid-dependent
    share at 0.25° is 63–64%, in line with the 55% inferred from derecho3.
  * **PR 1** already removes most of that (≈ 45 → 13.5 s at 0.25°). What
    remains fits T₀ + c·N_lon·N_lat (RMS 0.13 / 0.17 s, vs 0.48 / 0.44 s for
    the sum; T₀ = 11.95 s, c = 2.86e-5 s per data point in both runs): the
    full-field `interp_time` on every patch call. Excess over 1.5° data:
    8.04 / 8.07 s (40%) at 0.1°, 1.61 / 1.75 s (12–13%) at 0.25°.
  * **Noise.** An earlier sequential (non-interleaved) version of the
    benchmark gave a 0.25° bilinear excess of 1.76 s on one run and 0.94 s
    on a rerun. The interleaved 0.1°/0.125° points are what resolve the
    PR 1 → PR 2 change; compare those.
  * **PR 2 target:** the bilinear excess at 0.1° drops from ≈ 8 s to the
    data-read cost (formatted OWI reads also scale with N_lon·N_lat, so the
    excess should not reach exactly zero; unmeasured estimate: a few tenths
    of a second).

- [ ] PR 2 implementation (maintainer) + verification + after profile.
  2026-12-20 draft: `set_data_fields` dispatches to `set_data_fields_legacy`
  (old loop, moved unchanged) or `set_data_fields_bilinear` (theory §5.7 A7:
  per-patch `ix/jy/wx/wy` tables, rank-3 block `B(3, i0:i1, j0:j1)`, pure
  `time_interval`, start-time check in the caller). Verified so far: 29/29
  tests in `test_met_forcing_aux.py` (incl. multi-patch and 4-thread OpenMP
  exact equality); `aux_owi.txt`, `aux_data.txt` reproduced bit for bit
  (default build). Since then: early `return` on the no-intersection branch
  added; `storm` is `intent(in)` in the bilinear routine; `spatial_interp`'s
  bilinear branch removed (it is legacy-only now); routines regrouped into a
  legacy block (`set_data_fields_legacy`, `storm_index`, `interp_time`,
  `spatial_interp`, `find_nearest`) and a bilinear block
  (`set_data_fields_bilinear`, `time_interval`, `bracket`, `weight`).
  Re-verified 2026-12-20: 29/29, goldens bit for bit. Open: review.

  After profile (2026-12-20, same machine and settings as the baseline, seed
  0; Fortran = draft on `ec933d0e`):

  | data spacing | bilinear PR 1 (run 1 / 2) | bilinear PR 2 | legacy |
  |---|---|---|---|
  | 0.1° | 19.87 / 19.89 s | 11.08 s | — |
  | 0.125° | 17.26 / 17.26 s | 10.99 s | — |
  | 0.25° | 13.44 / 13.57 s | 10.84 s | 45.25 s |
  | 0.5° | 12.29 / 12.35 s | 10.87 s | 27.39 s |
  | 1.0° | 11.97 / 11.96 s | 10.83 s | 18.71 s |
  | 1.5° | 11.83 / 11.82 s | 10.85 s | 16.63 s |

  Excess of 0.1° over 1.5° drops from 8.04 / 8.07 s (40%) to 0.22 s (2%),
  about the estimated OWI read cost; the product-model slope drops from
  2.86e-5 to 8.4e-7 s per data point (34×). T₀ also drops by ≈ 1.1 s
  (11.95 → 10.84 s): the per-cell binary searches (3 per cell in PR 1) are
  gone. Net: 1.8× faster than PR 1 at 0.1°, 4.2× faster than legacy at
  0.25°. Legacy is unchanged (excess 28.6 s, 63%), as expected.
- [x] **Patch/extent intersection asymmetry** (maintainer decision
  2026-12-20: fix in this PR as a separate commit; bilinear path only, legacy
  keeps the old test so it still reproduces v5.15.0 exactly).
  Fixed 2026-12-20: the patch box uses `xlower - (mbc - 0.5) dx` and
  `ylower - (mbc - 0.5) dy`. Verified: 31/31 in `test_met_forcing_aux.py`
  (both `past_data_edge` cases now pass); `aux_owi.txt` and `aux_data.txt`
  unchanged, bit for bit (their data covers the whole domain). The
  test that skips patches outside the data (pre-existing, both paths) uses
  `xlower`/`ylower` without the low-side ghost cells but `xhi`/`yhi` with the
  high-side ones, so low-side ghost cells of a patch just past the data's high
  edge get ambient instead of forcing. `rpn2_geoclaw` reads the ghost pressure
  at the patch interface, so the solution depends on the patch layout.
  Test (red, 2026-12-20): `test_gridded_patch_past_data_edge_matches_single[x,y]`,
  OWI data cropped with no ramp to end 0.1° short of a patch boundary; 100
  patches vs one differ in every cell (max |Δh| 0.17 m, |Δhu| 18 m²/s at 3 h).
  Control: the same crop with the edge where no low-side ghost reaches the data
  gives identical solutions, so the difference is this bug. In practice it
  needs data that ends inside the domain; the default 1° crop ramp makes the
  forcing near the edge almost ambient, so the effect there should be small
  (reasoning, not measured).
  Also found while testing: `73c22b65` did not compile (`storm` made
  `intent(in)` in the gridded routines but not in `set_data_fields_def` in
  `met_forcing_module.f90`); fixed.
- [x] `spatial_interp`'s `interp_code == 1` branch removed (2026-12-20);
  the bilinear path evaluates inline. The function is legacy-only and goes
  with legacy in v5.16.
- [ ] Follow-up, outside PR 1: time-matching tolerance. `TRACKING_TOLERANCE =
  1e-10_wp` (gridded) and `1d-10` (parametric) are absolute tolerances in
  seconds. Above |t| ~ 5e5 s they are already below one ulp, so they act as
  exact equality; `epsilon(1.0_wp)` is dimensionless and is not a drop-in
  replacement. Preferred: a relative test in both modules,
  `abs(t - t0) <= TIME_RTOL * max(1, |t|, |t0|)` with `TIME_RTOL` a small
  multiple of `epsilon(1.0_wp)`, so it follows `wp`. Related: a
  codebase-wide working-precision module (with Randy), which would replace
  the module-local `wp`.
