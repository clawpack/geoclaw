# Gridded met forcing — spatial interpolation fix

*Status: **PR 1 tests in place (red on `main`); theory and algorithms written up
for review; fix not implemented**. Branch `met-interp-bilinear`, rebased and
re-verified against `main` @ `a419e353` (2026-12-16: 5 `test_gridded_interp_*`
red, other 9 green).*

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

1. **O(1) index on uniform axes.** At read time, detect a uniform axis
   (`max |Δ_k − Δ̄| ≤ ε·|Δ̄|`) and store `lon₁` and `1/Δ`. Then
   `i = clamp(floor((x − lon₁)/Δ) + 1, 1, N−1)`. Non-uniform axes fall back to
   PR 1's search.
2. **Separable per-patch weights.** x depends only on `i` and y only on `j`.
   Precompute `(ix, wx)` for each `i` and `(jy, wy)` for each `j` once per patch,
   and share them across u, v and p.
3. **Corner-only time interpolation.** Drop the full-field `interp_time` per
   patch. Interpolate in time only the four stencil corners per cell. This is
   thread-safe, needs no module state and needs no cache invalidation.
   (Alternative: cache the time-interpolated field per `t`. It is faster when
   the patch count is large, but it adds shared mutable state under OpenMP.
   Not recommended unless profiling shows a need.)
4. **`storm_index`.** Stop resetting `last_storm_index` on each call. Compute
   the time index once per `t` without writing module state from threads,
   e.g. return the index and let the caller keep it, or update it in a
   serial region.

**Not a numerical decision**, provided the arithmetic matches PR 1's formula.
Reordering operations can move the last few bits, so the requirement is
"equal to round-off", not "byte-identical".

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

* Every aux golden, including the regenerated ones from PR 1, reproduces to
  the existing `rtol=1e-14, atol=1e-8`.
* A non-uniform-axis case exercises the fallback.
* An OpenMP run (≥ 2 threads) matches the serial run.
* Before/after profile on a short 0.25° case, reporting the share of time in
  `set_data_fields` and the wall-time change. This confirms or refutes the
  55% inference.

## Open questions

| # | Question | Recommendation |
|---|---|---|
| 1 | PR 1 and PR 2 as separate PRs, or one PR with two commits? | **Separate.** PR 1 is small and changes results. PR 2 is reviewed as "equal to PR 1 to round-off". |
| 2 | Uniform fast path only, or also a non-uniform fallback? | **Both.** PR 1's search is the fallback anyway, and netCDF axes are not guaranteed uniform. |
| 3 | `interp_time`: corner-only, or a per-`t` cache? | **Corner-only.** It is thread-safe. Revisit only if the profiler says so. |
| 4 | Fix `storm_index` / `last_storm_index` here? | **Yes, in PR 2.** It is performance and thread-hygiene only, with no results change. |
| 5 | Announce the regression-data change upstream? | **Yes.** Add a CHANGES/release-notes entry for PR 1 as a behavior change affecting all gridded forcing. |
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
- [ ] Unsupported-layout visibility (theory doc §1.6), outside PR 1: Python
  write-time check for 2-D coordinates / mismatched field shapes, and the
  user-docs table (`met_forcing_docs_plan.md` item B).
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
- [ ] PR 2 implementation + round-off equivalence + profile.
- [ ] Follow-up, outside PR 1: time-matching tolerance. `TRACKING_TOLERANCE =
  1e-10_wp` (gridded) and `1d-10` (parametric) are absolute tolerances in
  seconds. Above |t| ~ 5e5 s they are already below one ulp, so they act as
  exact equality; `epsilon(1.0_wp)` is dimensionless and is not a drop-in
  replacement. Preferred: a relative test in both modules,
  `abs(t - t0) <= TIME_RTOL * max(1, |t|, |t0|)` with `TIME_RTOL` a small
  multiple of `epsilon(1.0_wp)`, so it follows `wp`. Related: a
  codebase-wide working-precision module (with Randy), which would replace
  the module-local `wp`.
