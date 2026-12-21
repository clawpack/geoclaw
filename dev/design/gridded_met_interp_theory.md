# Spatial interpolation of gridded met forcing: theory and algorithms

*Status: **proposal, for review before implementation (PR 1)**. Branch
`met-interp-bilinear`, verified against `main` @ `a419e353`.*

Companion to [`gridded_met_interp.md`](gridded_met_interp.md), which records the
PR plan, decisions, verification plan and progress. This document holds the
mathematics and the algorithms. It states the properties the new
`spatial_interp` must have and gives pseudocode precise enough to
implement and review against. The Fortran is written by the maintainer. This
document deliberately contains no Fortran.

## Contents

1. [Setting and notation](#1-setting-and-notation)
2. [The current operator and why it is
   wrong](#2-the-current-operator-and-why-it-is-wrong)
3. [Bilinear interpolation on a rectilinear
   grid](#3-bilinear-interpolation-on-a-rectilinear-grid)
4. [Floating point: what "exact" can
   mean](#4-floating-point-what-exact-can-mean)
5. [Algorithms](#5-algorithms)
6. [Verification: properties to tests](#6-verification-properties-to-tests)
7. [Open questions](#7-open-questions)
8. [References and provenance](#8-references-and-provenance)

---

## 1. Setting and notation

### 1.1 The data

A gridded met forcing provides, at each data time $t^n$, three fields ($u_{10}$,
$v_{10}$, $p$) on a **rectilinear** (tensor-product) grid

$$ \mathcal{G} = \{ (a_i, b_j) : 1 \le i \le N_x,\ 1 \le j \le N_y \}, $$

where $a$ is the longitude axis and $b$ the latitude axis, as stored in
`storm%longitude` and `storm%latitude` **after** all read-time transformations
in `set_storm`:

1. longitude wrap (`lon_wrap = 360`: $a \mapsto a - 360$ where $a > 180$);
2. registration shift ($a \mapsto a + x_\text{shift}$, $b \mapsto b +
   y_\text{shift}$);
3. crop to `crop_extent` (`crop_indices`, a contiguous index block);
4. latitude flip to ascending order.

The data spacings are $h^x_i = a_{i+1} - a_i$ and $h^y_j = b_{j+1} - b_j$, or
$h^x$, $h^y$ (and $h$ in 1-D) when an axis is uniform.

**Notation.** $h$ always means a *data* spacing, as in the usual
numerical-analysis convention. $\Delta x$, $\Delta y$ are reserved for the
GeoClaw grid (the patch's `dx`, `dy`), matching the code. Water depth, GeoClaw's
other $h$, does not appear in this document.

The grid is **not** assumed uniform. OWI ASCII grids are uniform by
construction, but netCDF axes are taken as written in the file.

### 1.2 The consumer

`set_data_fields` evaluates the forcing at GeoClaw cell centers $(x, y)$ on
every patch, every step (from `b4step2`) and at `setaux`. For each center inside
the data extent

$$ E = [a_1, a_{N_x}] \times [b_1, b_{N_y}] $$

it calls `spatial_interp` once per field on the time-interpolated arrays, then
applies the scaling factors and the edge ramp. Everything outside
`spatial_interp` (time interpolation, ramp, scaling, the extent test) is out of
scope here and must not change in PR 1.

### 1.3 What we are choosing

A **spatial interpolation operator** $\mathcal{I}$ that maps nodal data $f_{ij}
= f(a_i, b_j)$ to a function $\mathcal{I}f$ defined on $E$ (and, for robustness,
on all of $\mathbb{R}^2$).

### 1.4 Standing assumptions

These are proposed as **checked preconditions** (Algorithm A4), not silent
assumptions:

* **(A1)** $N_x \ge 2$ and $N_y \ge 2$.
* **(A2)** Both axes are strictly increasing: $a_1 < a_2 < \dots < a_{N_x}$ and
  $b_1 < \dots < b_{N_y}$. Equivalently, $h^x_i > 0$ and $h^y_j > 0$.
* **(A3)** Query points and data are finite (no NaN or Inf).

(A1) and (A2) are enforced in `set_storm`. (A3) is the caller's contract and is
not checked in the hot path.

### 1.5 Scope: grids, coordinates and the data GeoClaw accepts

**Uniform spacing is not assumed.** Nothing in §3 needs equal spacing: the
weights, the properties and the error bound are all per cell. Uniformity matters
only to *cost*, through PR 2's O(1) index (§5.6). The current code is the
opposite: it hard-wires $a_2 - a_1$ as the spacing everywhere. Three practical
sources of non-uniformity:

* **Native non-uniform axes**, e.g. Gaussian-grid latitudes or a regional model
  with stretched spacing written to netCDF as 1-D axes.
* **Single-precision coordinates.** Axes stored as `float` and promoted to
  `real(kind=8)` are uniform only to about $10^{-7}$ relative. A spacing like
  $0.1^\circ$ is not representable, so $a_{i+1} - a_i$ varies in the last bits of
  the single-precision value. Multiples of $2^{-k}$ (0.25, 0.5) are exact.
* **Crop and shift** keep spacing but change the values; a shift that is not a
  multiple of the spacing's binary representation perturbs the differences in
  the last bits.

PR 1's binary search is exact for all of these. PR 2's uniformity test must be
written with the single-precision case in mind (§5.6).

**The interpolation is done in the data's own coordinates.** With
`coordinate_system = 2`, GeoClaw cell centers and the met axes are both in
degrees, and $\mathcal{I}$ treats $(\lambda, \phi)$ as plain Cartesian
parameters. This is the correct choice for data that are themselves given on a
regular longitude–latitude grid. It is not bilinear in physical distance: the
east–west spacing of a cell is $R\cos\phi\, h^x$, which varies with
latitude. Two consequences:

* The error bound of §3.4 holds in degrees, with derivatives in degrees. In
  physical units $f_{\lambda\lambda} = (R\cos\phi)^2 f_{ss}$ and $h^s = R
  \cos\phi\, h^x$, so the bound is the same expression in the local
  physical spacing. No metric correction is needed.
* Within one data cell $\cos\phi$ changes by $O(h^y \tan\phi)$, e.g.
  about 2.2% across a $1.5^\circ$ cell at $40^\circ$N. This affects how
  "rectangular" a cell is physically, not the accuracy of the interpolant.

With `coordinate_system = 1` (Cartesian metres) the operator is unchanged, but
the met axes must be in the same units as the domain, e.g. projected data with
`x_shift`/`y_shift` to register it. That unit agreement is not checked here; it
belongs with [`units_policy.md`](units_policy.md).

**What "gridded data" means here.** The operator supports exactly the data the
readers produce:

* **Rectilinear grids**: two 1-D monotone coordinate axes, all three fields on
  the same nodes. Uniform or not.
* **Point (node-registered) values.** Each datum is taken as the value *at*
  $(a_i, b_j)$. Data that are cell averages (pixel-registered) are interpreted
  as point values at the cell centers. That is a reasonable second-order
  approximation for smooth fields, but it is an interpretation, not a
  conversion.

Everything else is out of scope for the Fortran reader. See §1.6.

### 1.6 Unsupported layouts: regrid once, before the run

These layouts come up in practice, and each has needed real work to bring into
GeoClaw. They are **not** supported by `spatial_interp` and must be converted
to a rectilinear lon–lat grid (§1.5) during preprocessing:

| Layout | Example | What conversion involves |
|---|---|---|
| Curvilinear grid, 2-D coordinate arrays | regional models on Lambert conformal or polar stereographic projections | invert the map, or interpolate scattered points, onto a lon–lat grid |
| Rotated-pole grid | rotated-pole regional models | rotate coordinates **and** wind vectors back to true north/east |
| Staggered fields | Arakawa C or B grids, $u$, $v$, $p$ on different nodes | average or interpolate each field onto common nodes |
| Unstructured or reduced grids | reduced Gaussian native output | interpolate onto a regular grid |
| Longitude seam inside the domain | 0–360 global file used across 0°, or a domain across 180° | rotate the axis and fields so the seam sits at an edge |

**Why not convert on the fly inside GeoClaw.** `set_data_fields` is called on
every patch at every step, and the forcing is interpolated in time between data
snapshots. On-the-fly conversion leaves two options, both poor:

* **(a) Store it.** Precompute the point-location and weights for every GeoClaw
  cell. That is memory proportional to the number of cells on every AMR level,
  and it is invalidated whenever the grid regrids.
* **(b) Recompute it.** Locate each cell in the curvilinear grid on every call.
  That is a 2-D search (or a map inversion) per cell, per field, per step: far
  more than the 1-D binary searches of §5.1, which are already the dominant
  cost in the current code (§2, and PR 2's motivation).

Regridding once in preprocessing costs $O(N_\text{data} \times N_t)$ a single
time, and the run then gets the cheap, separable rectilinear path. The regrid is
itself an interpolation step, so it adds its own error. It should target a grid
at least as fine as the source and be done once, with the method recorded.

**Making this visible to users.** Until 2026-12-20 nothing told a user that
their layout was unsupported until results looked wrong. Now:

* **netCDF, when the descriptor is written** (`MetInspector._check_grid_layout`,
  run by `GriddedMetForcing.write_data`): rejects 2-D (curvilinear)
  coordinates, unstructured / reduced grids (longitude and latitude along one
  dimension), and rotated-pole grids (CF `grid_longitude`/`grid_latitude`
  axes or a `rotated_latitude_longitude` grid mapping), each with a message
  that names the layout and asks for a regrid. It also checks the axes as A4
  will: at least 2 points, longitude strictly increasing as stored or after
  the 0–360 → −180–180 shift, latitude strictly monotone. Staggered fields
  were already rejected (fields on different dimensions); the message now
  names staggering.
* **OWI, when the files are written** (`data_storms.write_owi`, before any
  file is opened): 1-D, strictly increasing axes with at least 2 points;
  uniform spacing to within half the header's last digit (5e-5°, which
  single-precision axes pass); fields of shape `(nt, ny, nx)`. Transposed
  fields are caught unless `nx == ny`.
* **Not checked in Python:** a projected grid (1-D `projection_x_coordinate`
  axes in metres, 2-D lon/lat alongside) is rectilinear and is accepted; it is
  only correct with a Cartesian domain (`coordinate_system = 1`), which the
  descriptor writer does not know. The seam inside the *cropped* domain is
  left to the Fortran preconditions (A4), which see the crop.
* **User docs** (still to do): a "supported met data layouts" section in the
  gridded met-forcing page planned in `met_forcing_docs_plan.md` (work item
  B), with this table.

---

## 2. The current operator and why it is wrong

### 2.1 What the code computes

For a uniform axis with spacing $h$, the current `spatial_interp`
brackets $x$ with

$$ i_- = \operatorname{nearest}(x - h), \qquad i_+ =
\operatorname{nearest}(x + h), $$

and applies the bilinear formula on the rectangle with corners $(a_{i_\pm},
b_{j_\pm})$. Away from the axis ends, $i_+ - i_- = 2$ for every $x$ (up to
ties). The scheme is therefore **linear interpolation over a stencil of width $2h$**
whose window slides with $x$. It also takes $h = a_2 - a_1$
as the spacing everywhere, so it is undefined in spirit on a non-uniform axis.

### 2.2 Node values are not reproduced

At a node $x = a_k$ the stencil is $\{a_{k-1}, a_{k+1}\}$ and the weights are
$\tfrac12, \tfrac12$:

$$ (\mathcal{I}_\text{old} f)(a_k) = \tfrac12 (f_{k-1} + f_{k+1}) = f_k +
\tfrac{h^2}{2} f''(\xi). $$

For a Fourier mode $f = e^{\mathrm{i}\kappa x}$ this is $\cos(\kappa h)\,
f(a_k)$, so the scheme damps every resolved wavelength at the nodes. In 2-D the
tensor product gives the average of the four diagonal neighbours, $\cos(\kappa_x
h^x)\cos(\kappa_y h^y)\, f$. This is exactly what the node test
measures on `main` (0.717 for the $u$ field, 0.825 for the pressure anomaly).

### 2.3 The error constant is four times too large

Linear interpolation over width $H$ has error bound
$\tfrac{H^2}{8}\|f''\|_\infty$ (§3.4). With $H = 2h$ the bound is
$\tfrac{(2h)^2}{8}\|f''\|_\infty = \tfrac{h^2}{2}\|f''\|_\infty$, four times the bilinear constant. The
scheme is still second order, so **a convergence-rate test alone cannot detect
the bug**. Neither can a linear test field, because linear interpolation over
any interval reproduces linear functions. The discriminating tests are node
reproduction and the error *constant*.

Peak attenuation follows directly. For a 1-D Gaussian of half-width $2^\circ$
sampled at spacing $h$, the peak loss is about 1.5% at $h =
0.25^\circ$, 16% at $1.0^\circ$ and 24% at $1.5^\circ$. Wind stress scales as
$|U|^2$, so a relative wind error $\delta$ becomes a stress error of about
$2\delta$.

### 2.4 The error is not even uniform

Near the axis ends `nearest` saturates. For $x \in [a_1, a_1 + h/2)$ the
stencil is $\{a_1, a_2\}$ (width $h$). The operator is therefore a
different scheme in the boundary strip than in the interior.

---

## 3. Bilinear interpolation on a rectilinear grid

### 3.1 One dimension

Given $x$, choose the **cell index** $i \in \{1, \dots, N-1\}$ with $a_i \le x
\le a_{i+1}$, and the **barycentric weight**

$$ w = \frac{x - a_i}{a_{i+1} - a_i} \in [0, 1]. $$

The piecewise-linear interpolant is

$$ (\mathcal{I}_x f)(x) = (1 - w)\, f_i + w\, f_{i+1}. $$

### 3.2 Two dimensions (tensor product)

With $(i, w_x)$ from the longitude axis and $(j, w_y)$ from the latitude axis:

$$ \boxed{ (\mathcal{I} f)(x, y) = (1-w_x)(1-w_y)\, f_{i,j} + w_x (1-w_y)\,
f_{i+1,j} +
(1-w_x)\, w_y\, f_{i,j+1} + w_x w_y\, f_{i+1,j+1} } $$

Equivalently $\mathcal{I} = \mathcal{I}_x \mathcal{I}_y = \mathcal{I}_y
\mathcal{I}_x$: interpolate along $x$ on rows $j$ and $j+1$, then along $y$, or
the other way round. The four weights are non-negative and sum to one.

### 3.3 Properties

Let $Q_1 = \operatorname{span}\{1, x, y, xy\}$.

Standard properties of tensor-product linear interpolation, stated without
proof (see §8):

**(P1) Interpolation.** $(\mathcal{I}f)(a_k, b_l) = f_{kl}$ for every node.

**(P2) Continuity.** $\mathcal{I}f$ is continuous ($C^0$) on $E$. At a cell
face $x = a_k$ either neighbouring cell gives the same value, **in exact
arithmetic**. Section 4 shows why the choice matters in floating point, and §5.1
fixes a deterministic rule.

**(P3) Reproduction of $Q_1$.** If $f \in Q_1$ then $\mathcal{I}f = f$ on $E$,
on any rectilinear grid, uniform or not.

**(P4) Discrete maximum principle.** For $w_x, w_y \in [0,1]$, $\min
f_\text{corners} \le (\mathcal{I}f)(x,y) \le \max f_\text{corners}$: no new
extrema, so no overshoot near sharp fronts. This is why the weights are clamped
(§5.2).

**(P5) Linearity, and preservation of constants.** $\mathcal{I}$ is linear in
the data, and $\mathcal{I}1 = 1$. Consequences:

* Any affine map of the data commutes with $\mathcal{I}$: $\mathcal{I}(\alpha
  f + \beta) = \alpha\, \mathcal{I}f + \beta$. The wind scaling, and the pressure
  form $P_a + (p - P_a)\, s$, can be applied before or after interpolation with
  identical results in exact arithmetic.
* $\mathcal{I}$ commutes with linear interpolation in time. Interpolating the
  four corners in time and then in space equals interpolating the full field in
  time and then in space. This is the justification for PR 2's corner-only time
  interpolation being "equal to PR 1 to round-off".

### 3.4 Error bound

**1-D.** For $f \in C^2[a_i, a_{i+1}]$ and $x$ in the cell,

$$ f(x) - (\mathcal{I}_x f)(x) = \tfrac12 f''(\xi)\,(x - a_i)(x - a_{i+1}),
\qquad |(x - a_i)(x - a_{i+1})| \le \tfrac14 (h^x_i)^2, $$

so $|f - \mathcal{I}_x f| \le \tfrac18 (h^x_i)^2 \max_\text{cell}
|f_{xx}|$.

**2-D.** Write $f - \mathcal{I}_x\mathcal{I}_y f = (f - \mathcal{I}_x f) +
\mathcal{I}_x(f - \mathcal{I}_y f)$. $\mathcal{I}_x$ takes convex combinations,
so $\|\mathcal{I}_x g\|_\infty \le \|g\|_\infty$. Hence, on the cell $[a_i,
a_{i+1}] \times [b_j, b_{j+1}]$,

$$ \boxed{ |f - \mathcal{I}f| \le \frac{(h^x_i)^2}{8} \max |f_{xx}| +
\frac{(h^y_j)^2}{8} \max |f_{yy}| } $$

The bound is **local**: on a non-uniform grid each cell has its own $h^x_i$, $h^y_j$.
It is sharp in the sense that equality is approached for quadratics at cell
midpoints. The mixed derivative $f_{xy}$ does not appear, because $Q_1$ already
contains $xy$. This is the bound `test_gridded_interp_error_bound` asserts. A
numpy model of the correct scheme on the test's Gaussian gives a ratio of about
0.70–0.72 of the bound.

**Convergence.** With all spacings scaled by $r$, the error scales as $r^2$. The
observed order on a smooth field is 2, with the constant four times smaller than
the current scheme's (§2.3).

### 3.5 Behaviour outside $E$ (constant extrapolation)

`set_data_fields` only calls `spatial_interp` for points with
`point_in_rectangle([x, y], ext)`, so in practice the query is always in $E$.
For robustness the operator is still made **total**. Clamp $i$ to $[1, N-1]$
**and** $w$ to $[0, 1]$. Outside $E$ this gives the value at the nearest point
of $E$ (constant extrapolation), so P4 holds everywhere. Clamping only $i$ would
give linear extrapolation, which can overshoot.

---

## 4. Floating point: what "exact" can mean

The requirement is that **when a query point coincides with a data node, the
data value comes back bit for bit**, and that this stays true through later
optimisation (PR 2). Bilinear interpolation guarantees this in exact arithmetic
(P1). In floating point it holds only if the weights and the evaluation formula
are chosen carefully. This section fixes those choices.

### 4.1 Exact weights at nodes

Write $\mathrm{fl}(\cdot)$ for the IEEE-754 double result.

* If $x = a_i$ bitwise, then $\mathrm{fl}(x - a_i) = 0$ exactly and $w = 0$
  exactly.
* If $x = a_{i+1}$ bitwise, then the numerator $\mathrm{fl}(x - a_i)$ and the
  denominator $\mathrm{fl}(a_{i+1} - a_i)$ are **the same operation on the same
  operands**, so they are equal, and their quotient is exactly 1.

**Requirement W1:** compute the weight as $\mathrm{fl}(\mathrm{fl}(x - a_i) /
\mathrm{fl}(a_{i+1} - a_i))$, with both differences formed from the stored
coordinates. Do **not** use a precomputed $1/h$ or a uniform $h$ in PR 1.
Either one breaks the $w = 1$ case, because $\mathrm{fl}(\mathrm{fl}(a_{i+1} -
a_i) \cdot \mathrm{fl}(1/h))$ need not be exactly 1.

### 4.2 Exact evaluation when a weight is 0 or 1

The two common ways to write linear interpolation are not equivalent in floating
point:

| Form | $w = 0$ | $w = 1$ |
|---|---|---|
| convex: $(1-w)\,f_0 + w\,f_1$ | $1 \cdot f_0 + 0 \cdot f_1 = f_0$ exactly | $0 \cdot f_0 + 1 \cdot f_1 = f_1$ exactly |
| update: $f_0 + w\,(f_1 - f_0)$ | $f_0$ exactly | $f_0 + \mathrm{fl}(f_1 - f_0)$, **not** $f_1$ in general |

The update form loses exactness at $w = 1$ whenever $f_1 - f_0$ rounds. Example:
$f_0 = 10^{17}$, $f_1 = 1$.

**Requirement W2:** evaluate in the convex form, either the four-term formula of
§3.2 or nested convex combinations (in $x$ on two rows, then in $y$). Both are
exact when each weight is 0 or 1. A fused multiply-add does not change this:
$\mathrm{fma}(w, f_1, (1-w) f_0)$ is also exact for $w \in \{0, 1\}$.

**Caveat.** Compiler flags that permit reassociation (`-Ofast`, `-ffast-math`)
may rewrite the convex form into the update form. The node test (§6) will catch
that. GeoClaw's default flags do not enable it.

### 4.3 Exact cell choice

By P2, the cell chosen at an interior face does not matter in exact arithmetic.
In floating point it matters for exactness. If the search returns $i = k - 1$
for $x = a_k$, the weight is $\mathrm{fl}(\mathrm{fl}(a_k - a_{k-1}) /
\mathrm{fl}(a_k - a_{k-1})) = 1$, still exact by §4.1. Both choices therefore
reproduce the node, **provided the weight is computed from the same cell's
endpoints**.

The danger is a search that finds the cell one way and computes the weight
another way. An example is PR 2's uniform fast path, $i = \lfloor (x - a_1)/h
\rfloor + 1$, which can land on the wrong side of a node by one ulp. The result
is then $w = 1 - \varepsilon$ or $w = -\varepsilon$, and the node value is off
by $O(\varepsilon)$.

**Requirement W3 (tie rule):** the cell index is the **unique** $i$ with $a_i
\le x < a_{i+1}$ for $a_1 \le x < a_N$, and $i = N - 1$ for $x \ge a_N$.
Consequences:

* an interior node $x = a_k$ always gets $i = k$, $w = 0$;
* the last node $x = a_N$ gets $i = N - 1$, $w = 1$;
* any faster search (PR 2) must return the **same** $i$. A floor-based index
  must be followed by a one-step correction against the stored coordinates
  (§5.6).

### 4.4 What "exact" does not cover

Node reproduction is bitwise only when the query coordinate is bitwise equal to
the stored node. GeoClaw cell centers are computed as $x_\text{lower} + (i -
\tfrac12)\Delta x$, and the stored axis has been shifted ($a + x_\text{shift}$),
so in a real run the two usually differ by a few ulps. The interpolation error
is then $O(\varepsilon\, |x|\, |\nabla f|)$, which is round-off. The node test
builds grids where cell centers and nodes agree to round-off and asserts `rtol =
1e-12`. A stricter bitwise check is possible only in a unit test that feeds
stored nodes straight to `spatial_interp`.

### 4.5 The maximum principle in floating point

With $w \in [0,1]$, $1 - w$ is exact for $w \ge \tfrac12$ (Sterbenz) and has a
relative error of at most $\varepsilon$ otherwise. The computed value therefore
lies within a few ulps of $[\min f_\text{corners}, \max f_\text{corners}]$. That
is enough. No extra clamp of the result is proposed.

---

## 5. Algorithms

Pseudocode uses 1-based indexing to match the Fortran, integer division `div`,
and the names of §1. Arrays are `a(1:Nx)` (longitude) and `b(1:Ny)` (latitude).
Field arrays are `F(1:Nx, 1:Ny)`, already interpolated in time.

### 5.1 A1: bracket (binary search with the W3 tie rule)

```text
function bracket(a, N, x) -> i
    # Pre:  N >= 2, a strictly increasing (A1, A2); x finite (A3).
    # Post: 1 <= i <= N-1 and
    #         a(i) <= x < a(i+1)   if a(1) <= x < a(N)
    #         i = 1                if x < a(1)
    #         i = N-1              if x >= a(N)
    lo = 1
    hi = N
    while hi - lo > 1:
        mid = div(lo + hi, 2)
        if a(mid) <= x:
            lo = mid
        else:
            hi = mid
    return lo
```

* **Invariant.** $lo < hi$; if $x \ge a_1$ then $a_{lo} \le x$; and either $hi =
  N$ or $x < a_{hi}$. The loop stops at $hi = lo + 1$, which with the invariant
  gives the post-condition.
* **Ties.** `a(mid) <= x` moves `lo` **onto** an equal node, so an interior node
  $x = a_k$ returns $k$ (W3). For $x \ge a_N$, `hi` never leaves $N$, so the
  result is $N - 1$.
* **Cost.** $\lceil \log_2 (N - 1) \rceil$ comparisons: 8 for $N = 200$, 10 for
  $N = 1000$. The current code does $O(N_x + N_y)$ work per call, plus four
  `minval`/`maxval` scans.
* **Out of range.** No separate branch is needed. $x < a_1$ yields 1 and $x \ge
  a_N$ yields $N - 1$; weight clamping (A2) completes the constant
  extrapolation.
* `pure`, with no module state, so it is safe under OpenMP.

### 5.2 A2: weight

```text
function weight(a, i, x) -> w
    # W1: both differences from stored coordinates; no cached 1/h.
    w = (x - a(i)) / (a(i+1) - a(i))
    w = min(1, max(0, w))        # constant extrapolation outside [a(1), a(N)]
    return w
```

The denominator is positive by (A2), so there is no division by zero. Inside the
cell the clamp changes nothing. At the ends it makes the operator total and
maintains P4. With NaN input the behaviour of Fortran `min`/`max` is processor
dependent. (A3) excludes NaN, so no guard is placed in the hot path.

### 5.3 A3: `spatial_interp` (the PR 1 kernel)

*After PR 2 (2026-12-20): this evaluation is done inline in
`set_data_fields_bilinear` from per-patch tables (A7c), and the `interp_code ==
1` branch was removed from `spatial_interp`. `spatial_interp` is now the legacy
stencil only and goes with legacy in v5.16. This section is kept as the
definition of the operator.*

Same interface as today: `pure`, arguments `(storm, x, y, F)`, returns a real.
No caller changes.

```text
function spatial_interp(storm, x, y, F) -> value
    a = storm%longitude ; Nx = size(a)
    b = storm%latitude  ; Ny = size(b)

    i  = bracket(a, Nx, x)
    j  = bracket(b, Ny, y)
    wx = weight(a, i, x)
    wy = weight(b, j, y)

    # W2: nested convex combinations.  Exact when wx, wy are 0 or 1.
    r0    = (1 - wx) * F(i, j  ) + wx * F(i+1, j  )
    r1    = (1 - wx) * F(i, j+1) + wx * F(i+1, j+1)
    value = (1 - wy) * r0        + wy * r1
    return value
```

What goes away: `find_nearest`, the `storm_dx` / `storm_dy` uniform-spacing
assumption, the out-of-bounds branch, and the four `minval`/`maxval` scans.

The nested form is chosen (§7, Q1). It is the four-term formula of §3.2
factored, satisfies W2, uses fewer multiplies, and is the natural shape for PR
2's separable weights. `bracket` and `weight` are module-level `pure`
procedures (§7, Q2). PR 2 is reviewed as round-off equal to PR 1, not bitwise.

### 5.4 A4: preconditions in `set_storm`

Placed once, after the latitude flip (~l.515) and before the time checks. That
point is reached by every read path (OWI ASCII, netCDF) and comes after the
wrap, shift and crop, so it checks the axis that `spatial_interp` actually sees.

```text
procedure check_axes(a, Nx, b, Ny)
    if Nx < 2 or Ny < 2:
        error "gridded met forcing: need at least 2 points on each axis
               after cropping (got Nx, Ny). Widen crop_extent."
    for k = 1 .. Nx-1:
        if not (a(k+1) > a(k)):
            error "gridded met forcing: longitude must be strictly increasing
                   after wrap/shift/crop; a(k)=..., a(k+1)=... at k=..."
    for k = 1 .. Ny-1:
        if not (b(k+1) > b(k)):
            error "... latitude ..."
```

* `not (a(k+1) > a(k))` rather than `a(k+1) <= a(k)`, so a NaN coordinate also
  fails.
* **Exit non-zero** (`error stop` or `stop 1`). A bare `stop` exits with status
  0, as does GeoClaw's NaN abort, so a test harness (or a batch script) cannot
  tell the run failed. The existing bare `stop`s in `set_storm` have the same
  problem; changing them is out of scope here.
* Name `lon_wrap` in the longitude message when `lon_wrap = 360`. The default
  is 180 and is logged for every netCDF file, so "when set" means 360.
* Cost: $O(N_x + N_y)$, once per run.
* Behaviour change on **malformed input only**. Cases that are currently
  silently wrong and will now stop with a message:
  * A crop narrower than one data spacing ($N = 1$). Today this reads `lon(2)`
    out of bounds; in the test it produces NaN forcing and a NaN abort that
    exits 0.
  * Descending longitude. Today `ext` is inverted, so `point_in_rectangle` is
    always false and no forcing is applied, without a warning.
  * `lon_wrap = 360` on a global 0–360 file with no crop, or with a crop that
    straddles the wrap seam. The in-place $a \mapsto a - 360$ produces $0,
    \dots, 180, -179.75, \dots$, which is non-monotone. Today the same malformed
    `ext` results. A proper fix (rotate the axis and the fields so the seam sits
    at the edge) is out of scope. The error message should name `lon_wrap` when
    it is set.

### 5.5 A5: the legacy switch (v5.15.1, removed in v5.16)

Decided 2026-12-16: bilinear becomes the default in v5.15.1, with a per-forcing
opt-out that reproduces the old behaviour bit for bit and warns.

**Python** (`met/gridded.py`, delegated through `met/storm.py` like `x_shift`):

```text
attribute spatial_interp in {'bilinear', 'legacy'}, default 'bilinear'
    - add 'spatial_interp' to the known-setting names (typo check, c6aca2fc)
    - on write: reject any other value (ValueError)
    - on write with 'legacy': warn (FutureWarning) that legacy interpolation
      smooths over 2Δ, does not reproduce data values, and is removed in v5.16
    - write one line after y_shift:  <code>   # Spatial interp (1 bilinear, 0 legacy)
```

**Fortran** (`gridded_met_forcing_module.f90`):

```text
set_storm:       read interp_code after y_shift; log it; reject codes other than 0 or 1
set_data_fields: unchanged call sites
spatial_interp:  if interp_code == LEGACY: return spatial_interp_legacy(storm, x, y, F)
                 else: A3
spatial_interp_legacy, find_nearest: the current bodies, moved verbatim
```

A module variable read inside a `pure` function is permitted (read only). The
branch is uniform across the run, so it predicts perfectly. If profiling
objects, PR 2 hoists it out of the cell loop.

**Test contract for the switch:** with `spatial_interp='legacy'`, the *current*
goldens (`aux_data.txt`, `aux_owi.txt`) must reproduce to the existing
tolerances. Keep them as `*_legacy.txt`. That proves the legacy path is the old
code, not a near copy.

### 5.6 A6 (PR 2 preview): uniform fast path that keeps W3

**Dropped 2026-12-18.** PR 2 computes the lookups once per patch row and
column, which makes the binary search negligible (`gridded_met_interp.md`, PR 2
item (a)). Kept for the record in case a profile ever calls for it.

Recorded here because W3 constrains it.

```text
at read time, per axis (hbar = (a(N) - a(1)) / (N - 1)):
    drift   = max_k |a(k) - (a(1) + (k-1) * hbar)|
    uniform = drift <= hbar / 4                    (store a(1), inv_h = 1/hbar)

function bracket_fast(a, N, x) -> i
    if not uniform: return bracket(a, N, x)
    i = clamp(floor((x - a(1)) * inv_h) + 1, 1, N-1)
    # one-step correction against stored coordinates restores W3 exactly
    if i < N-1 and a(i+1) <= x: i = i + 1
    else if i > 1 and x < a(i):  i = i - 1
    return i
```

The weight is still computed by A2 from the stored coordinates (W1).

The uniformity test is about the *index estimate*, not exact spacing. If every
node lies within $\bar h/4$ of its uniform position, the floor estimate is off
by at most one cell and the single correction step restores W3 exactly. A tight
relative tolerance on the spacings (say $10^{-10}$) would wrongly reject
single-precision axes (§1.5), which then lose the fast path but stay correct. The PR 2 test
that `bracket_fast` equals `bracket` on every query, including all nodes, is
cheap and should be added.

### 5.7 A7 (PR 2): per-patch evaluation, `set_data_fields_bilinear`

**Goal.** Produce the same `aux` values as PR 1, which interpolates the whole
data grid in time (`interp_time`) and then calls A3 once per cell per field.
The cost should scale with the patch, not with the data grid. Plan items 1, 3
and 4 of `gridded_met_interp.md` (PR 2) are the three parts below. Nothing here
is new numerics: every value is computed from A1–A3 and `interp_time`'s
formula with the same operands in the same order.

**Notation.** Patch cells are $i = 1-m_{bc}, \dots, m_x + m_{bc}$ and
$j = 1-m_{bc}, \dots, m_y + m_{bc}$. Cell centres are
$x_i = x_{lower} + (i - \tfrac12)\,\Delta x$ and
$y_j = y_{lower} + (j - \tfrac12)\,\Delta y$, the same expressions as today.
Data times are $\tau_1 < \dots < \tau_M$ (`storm%time`, **integer** seconds),
and the stored fields are $u^k, v^k, p^k$ for $k = 1, \dots, M$.

#### Why it is exact

1. **Separability.** In A3, the cell index $i^x$ and weight $w^x$ depend only
   on $x$, and $j^y$, $w^y$ depend only on $y$. All cells in a patch column
   share one $x_i$, and all cells in a row share one $y_j$. Computing
   `ix(i)` $= \text{bracket}(a, N_x, x_i)$ and `wx(i)` $= \text{weight}(a,$
   `ix(i)`$, x_i)$ once per column (and `jy(j)`, `wy(j)` once per row) therefore gives the
   same bits that A3 computes per cell. `bracket` and `weight` are `pure` and
   get identical arguments. The three fields share the tables.
2. **Locality.** A3 at cell $(i, j)$ reads $F$ only at nodes
   `ix(i)`, `ix(i)+1` × `jy(j)`, `jy(j)+1`. The patch therefore reads only the block
   $$
   \mathcal B = [i_0, i_1] \times [j_0, j_1], \qquad
   i_0 = \min_i ix(i),\; i_1 = \max_i ix(i) + 1,\quad
   j_0 = \min_j jy(j),\; j_1 = \max_j jy(j) + 1 .
   $$
   Because $1 \le ix(i) \le N_x - 1$ (A1 post-condition), $\mathcal B$ always
   lies inside the data. `interp_time` works node by node, so interpolating
   only the nodes in $\mathcal B$ gives the same values there as
   interpolating the whole field.
3. **Stateless time index.** The interval comes from $t$ alone by a binary
   search, with no module variable read or written. This is what makes the
   routine safe in the OpenMP patch loop.

#### A7a: time interval

```text
pure subroutine time_interval(tau, M, t, k, wt, hold)
    # in:  integer tau(:)  -- storm%time, integer seconds, strictly increasing, M >= 2
    #      real(wp) t      -- caller guarantees t >= tau(1) - TRACKING_TOLERANCE
    # out: integer k, real(wp) wt, logical hold   (all always defined)
    if t >= tau(M):
        k = M ; wt = 0 ; hold = true         # hold the last field, no weight
        return
    k    = bracket(real(tau, wp), M, t)      # A1: tau(k) <= t < tau(k+1); t < tau(1) gives k = 1
    wt   = (t - tau(k)) / (tau(k+1) - tau(k))     # NOT clamped; mixed-mode, see below
    hold = false
```

* Three outputs of different types, so a subroutine, not a function.
* **`pure`, so the start-time check is in the caller.** `stop` is not allowed
  in a `pure` procedure before Fortran 2018 (`error stop`), and GeoClaw does
  not require a 2018 compiler. `set_data_fields_bilinear` is not pure, so it
  checks `t < tau(1) - TRACKING_TOLERANCE` (print, `stop 1`) before the call.
  It cannot happen today (`set_storm` checks the start time and $t$ only
  increases), but without it $k = 1$ and $w_t < 0$ would extrapolate silently.
* **Casts.** Fortran promotes integers to real in mixed-mode arithmetic
  (`t - tau(k)`, `t >= tau(M)`), so the weight needs no explicit casts.
  Actual arguments are *not* converted, so `bracket`'s `real(wp) :: a(:)`
  needs `real(tau, wp)`: a temporary of length $M$ (tens to hundreds) on each
  call. The alternative is a one-off integer copy of A1's loop comparing
  `tau(mid) <= t`. Both give the same $k$.
* **Same bits as PR 1.** `interp_time` converts by assignment
  (`tnm = storm%time(i-1)`, `real(kind=8)`) and computes
  `(t - tnm) / (tn - tnm)`. Times are whole seconds far below $2^{53}$, so
  the conversion is exact, and the difference `tau(k+1) - tau(k)` is exact
  whether formed in integer or real arithmetic. $w_t$ is **not** clamped. For $\tau_1 - \text{TOL} \le t < \tau_1$ it is
  slightly negative, as in PR 1.

Agreement with PR 1 (`storm_index` after the reset to 2 in `interp_time`):

| $t$ | PR 1 interval, weight | A7a | Same bits? |
|---|---|---|---|
| $\tau_1 - \text{TOL} \le t < \tau_1$ | $[1,2]$, $w_t \lesssim 0$ | $[1,2]$, same $w_t$ | yes |
| $\tau_k < t < \tau_{k+1}$ | $[k, k+1]$ | $[k, k+1]$ | yes |
| $t = \tau_k$, $3 \le k \le M-1$ | $[k, k+1]$, $w_t = 0$ | same | yes |
| $t = \tau_2$ ($M \ge 3$), or within TOL above it | $[1,2]$, $w_t \approx 1$ | $[2,3]$, $w_t \approx 0$ | round-off; A7a returns $u^2$ exactly |
| $t \ge \tau_M$ ($M \ge 3$) | hold $u^M$ | hold $u^M$ | yes |
| $M = 2$, $\tau_2 - \text{TOL} < t < \tau_2$ | $[1,2]$, $w_t \approx 1$ | same | yes |
| $M = 2$, $\tau_2 \le t < \tau_2 + \text{TOL}$ | $[1,2]$, $w_t \approx 1$ | hold $u^2$ | round-off |
| $M = 2$, $t \ge \tau_2 + \text{TOL}$ | hold $u^2$ | hold $u^2$ | yes |
| $t < \tau_1 - \text{TOL}$ | out-of-bounds bug ($i = -1$ is not caught) | `stop` | — |

The only differences are at the second data time (and within TOL above it). PR 1's tolerance branch keeps
the first interval with $w_t = 1$, and $(u^2 - u^1)\cdot 1 + u^1$ need not equal
$u^2$ in floating point. Output frames do not land there (`b4step2` sets the
forcing at the step start), so the tests are not affected.

#### A7b: time interpolation of the block

```text
# B(1:3, i0:i1, j0:j1): field index first, n = 1 (u), 2 (v), 3 (p)
if hold:
    B(1,:,:) = storm%wind_u  (i0:i1, j0:j1, M)
    B(2,:,:) = storm%wind_v  (i0:i1, j0:j1, M)
    B(3,:,:) = storm%pressure(i0:i1, j0:j1, M)
else:
    B(1,:,:) = (storm%wind_u(i0:i1,j0:j1,k+1) - storm%wind_u(i0:i1,j0:j1,k)) * wt  &
               + storm%wind_u(i0:i1,j0:j1,k)
    B(2,:,:) = ... same with wind_v
    B(3,:,:) = ... same with pressure
```

The storm keeps the three fields as separate components, so this is three
statements, not a loop.

This is `interp_time`'s expression with its `i` renamed $k+1$ and `i - 1`
renamed $k$. Keep this form and operand order. The convex form
$(1 - w_t)F^k + w_t F^{k+1}$ is better in principle (exact at both ends), but
it rounds differently from PR 1, so it is not used in PR 2.

Declare `B` as `allocatable` and allocate it as `B(3, i0:i1, j0:j1)` after
the tables are built, so `ix(i)`, `jy(j)` index it directly. With the field
first, the three values at a node are contiguous. Do not use automatic arrays. A coarse level-1 patch over fine data can
touch a large block (a 60-cell patch spanning 60° over 0.1° data:
600 × 600 × 3 × 8 B ≈ 8.6 MB), and automatic arrays live on the OpenMP thread
stack.

#### A7c: the routine

```text
subroutine set_data_fields_bilinear(maux, mbc, mx, my, xlower, ylower,
                                    dx, dy, t, aux, wind_index, pressure_index, storm)
    a = storm%longitude ; Nx = size(a)
    b = storm%latitude  ; Ny = size(b)
    ext, ramp_eff as in the legacy routine

    # patch box from the outermost ghost-cell centres on BOTH sides
    xlo = xlower - (mbc - 0.5) * dx ; xhi = xlower + (mx + mbc - 0.5) * dx
    ylo = ylower - (mbc - 0.5) * dy ; yhi = ylower + (my + mbc - 0.5) * dy
    if [xlo, ylo, xhi, yhi] does not intersect ext:
        aux(wind) = 0 ; aux(pressure) = Pa
        return

    # 1. per-column and per-row lookup tables (separability)
    for i = 1-mbc .. mx+mbc:
        xc(i) = xlower + (i - 0.5) * dx
        ix(i) = bracket(a, Nx, xc(i))
        wx(i) = weight(a, ix(i), xc(i))
    for j = 1-mbc .. my+mbc:
        yc(j) = ylower + (j - 0.5) * dy
        jy(j) = bracket(b, Ny, yc(j))
        wy(j) = weight(b, jy(j), yc(j))

    # 2. block the patch reads (locality)
    i0 = minval(ix) ; i1 = maxval(ix) + 1
    j0 = minval(jy) ; j1 = maxval(jy) + 1

    # 3. time: A7a, then A7b into B(1:3, i0:i1, j0:j1)
    if t < tau(1) - TRACKING_TOLERANCE: print message ; stop 1
    call time_interval(storm%time, size(storm%time), t, k, wt, hold)
    allocate B(3, i0:i1, j0:j1) ; fill by A7b

    # 4. cells: A3's evaluation with table lookups instead of searches
    field_indices = [wind_index, wind_index + 1, pressure_index]
    for j = 1-mbc .. my+mbc:
        for i = 1-mbc .. mx+mbc:
            if point_in_rectangle([xc(i), yc(j)], ext):
                for n = 1 .. 3:
                    r0 = (1 - wx(i)) * B(n, ix(i), jy(j)  ) + wx(i) * B(n, ix(i)+1, jy(j)  )
                    r1 = (1 - wx(i)) * B(n, ix(i), jy(j)+1) + wx(i) * B(n, ix(i)+1, jy(j)+1)
                    aux(field_indices(n), i, j) = (1 - wy(j)) * r0 + wy(j) * r1
                taper and scaling exactly as legacy (d, ramp, Pa, scalings)
            else:
                aux(wind:wind+1, i, j) = 0 ; aux(pressure, i, j) = Pa
    deallocate B
```

* **Names.** Fortran is case-insensitive, so a table `I(:)` would clash with
  the loop variable `i`. Each table is named for its axis: `xc`, `ix`, `wx`
  are per patch column `i`; `yc`, `jy`, `wy` per patch row `j`. `ix(i)` is
  the data column along x for patch column `i`, and `jy(j)` the data row
  along y. These are the names used in `gridded_met_interp.md`.
* **Tables.** `ix`, `jy` are `integer` and `xc`, `wx`, `yc`, `wy` are
  `real(wp)`, with bounds `(1-mbc:mx+mbc)` or `(1-mbc:my+mbc)`. They are
  small enough to be automatic arrays.
* **No pointers.** Looping over fields with pointers would need a wrapper type
  (Fortran has no arrays of pointers) and `target` on `storm`, and the
  aliasing can block optimization of the inner loop. The rank-3 `B` plus
  `field_indices` does the same job.
* **Evaluation.** The three-line evaluation is A3 without the search. Moving it
  into a small `pure` function `bilinear(B, i, j, wx, wy)` is fine as long as
  the operand order stays the same.
* **Patch box includes the ghost cells on both sides.** The test inherited
  from PR 1 used `xlower`/`ylower` (no low-side ghost cells) but `xhi`/`yhi`
  (with the high-side ones). A patch just past the high edge of `ext` then
  failed the test while its low-side ghost cells lay inside `ext`, and those
  ghosts got ambient values instead of the forcing the neighbouring patch
  computes at the same points. `rpn2_geoclaw` reads the ghost pressure at the
  patch interface, so the solution depended on the patch layout
  (`test_gridded_patch_past_data_edge_matches_single`). Fixed 2026-12-20 in
  the bilinear path only. The legacy path keeps the old test so that it still
  reproduces v5.15.0 exactly; it goes in v5.16.
* **The early `return` matters.** Without it, the cell loop would still run
  on a patch that misses the data. The result is the same (every cell is
  outside `ext`), but the tables and the block are wasted work.
* **Out-of-extent columns.** Columns outside `ext` still get clamped table
  entries (`ix` $= 1$ or $N_x - 1$), so they can widen $\mathcal B$ by at most one
  data cell on each side. Their cells are skipped by `point_in_rectangle`, as
  in PR 1.
* **Module state.** Nothing in the routine writes module state. `last_storm_index`,
  `storm_index` and `interp_time` are used only by the legacy routine and go
  with it in v5.16.

**Cost per call.** Lookups take $(m_x + m_y + 4 m_{bc}) \lceil\log_2 N\rceil$
comparisons. Time interpolation takes $3|\mathcal B|$ operations, where
$|\mathcal B| \approx$ (patch extent / data spacing + 2)², and the cell loop is
$3 m_x m_y$ evaluations. The full-grid term $3 N_x N_y$ of PR 1 is gone, which
is the ≈ 8 s excess at 0.1° in the `gridded_met_interp.md` baseline.

**Equivalence and how it is tested.** Under the same compiler and flags, every
`aux` value is produced by the same operations on the same operands as in
PR 1. The only exception is the second-data-time case of A7a. An optimizing
build may still contract `a*b + c` into fused multiply-adds differently in the
new loop than in the old one, so PR 1 and PR 2 are compared at round-off (the
goldens, RTOL/ATOL), not bitwise. That matches the §5.3 review rule. Bitwise
checks are made within one build: one patch vs 100 patches, and 1 vs 4 OpenMP
threads (§6, `test_gridded_multipatch_*`, `test_gridded_openmp_matches_serial`).

Measured 2026-12-20 on the maintainer's implementation (default build, no
`-O`, gfortran 16.2, Apple M5): `aux_owi.txt` and `aux_data.txt` reproduced
bit for bit (3600/3600 values each), and all 29 tests in
`test_met_forcing_aux.py` pass.

---

## 6. Verification: properties to tests

Existing tests are in `tests/regression/met_forcing/test_met_forcing_aux.py`
(OWI harness `_build_run_gridded`, time-constant fields). On `main` @ `a419e353`
plus the tests below: 24 tests, 15 fail as intended, the other nine pass.
`_run_last_frame` fails with a clear message when a run ends early with status
0 (NaN abort or bare `stop`), instead of an unreadable-output error.

| Property | Test | Status |
|---|---|---|
| P1 + W1–W3 (node reproduction) | `test_gridded_interp_reproduces_nodes`: nodes on cell centers, non-polynomial field, `rtol=1e-12` | exists, red |
| P1 at the **last** node ($w = 1$, W3) | `test_gridded_interp_reproduces_nodes[0]`: `pad = 0`, so the met axes equal the cell centers and $x = a_N = 4.75$ (exact in binary; `point_in_rectangle` is inclusive; ramp = 1 with no crop) exercises $i = N-1$, $w = 1$. `[1]` is the original padded case | exists, red |
| §3.4 bound | `test_gridded_interp_error_bound[h]`, $h = 1, \tfrac12, \tfrac14$; target about 0.70–0.72 of the bound | exists, red |
| Order 2 with the smaller constant | `test_gridded_interp_convergence`; target rates about 1.97, 2.00 | exists, red |
| Non-uniform axis (A1 correctness) | `test_gridded_interp_nonuniform_axes`: netCDF, nodes on an irregular subset of cell centers (both axes), non-polynomial field; node values exact and every cell equal to an independent numpy bilinear evaluation, `rtol=1e-12`. On `main` the run ends in a NaN abort (exit 0) | exists, red |
| P4 (no overshoot) | `test_gridded_interp_max_principle`: tanh fronts on an offset OWI grid; aux within the bracketing corners' min/max ± 8 ulps. On `main`: 99 cells outside, worst 7.4 m/s | exists, red |
| A4 preconditions | `test_set_storm_rejects_single_point_axis` (message names `crop_extent`), `_descending_longitude` (`longitude`, `strictly increasing`), `_lon_wrap_seam[no_crop, crop_across_seam]` (`lon_wrap`); each requires a non-zero exit | exist, red |
| A5 legacy | `test_spatial_interp_setting` (Python only: default, file line right after y_shift, round trip, `ValueError`, `FutureWarning`, `Storm` delegate); `test_legacy_spatial_interp_{owi,netcdf}_golden` against `aux_{owi,data}_legacy.txt` (copies of the pre-fix goldens) | exist, red |
| Pinned behaviour | crop/ramp, latitude flip, shift, OWI↔netCDF equivalence tests pass unchanged | exist, green |
| Goldens | regenerate `aux_data.txt`, `aux_owi.txt` (`GEOCLAW_REGEN=1`); record the max abs/rel change per field; parametric goldens must not move | after PR 1 |

A non-uniform test needs the netCDF path, because OWI grids are uniform by
construction. `test_netcdf_forcing_aux` shows that the netCDF build is already
available to this file.

**Why not a $Q_1$ manufactured field for the non-uniform test?** P3 holds on
*any* bracketing rectangle, so a $Q_1$ field is reproduced even when the search
picks the wrong cell. It does not test A1. Node reproduction on a non-polynomial
field does.

---

## 7. Open questions

| # | Question | Recommendation | Decision |
|---|---|---|---|
| 1 | Four-term or nested evaluation in A3? | Either satisfies W2. Nested is cheaper and matches PR 2's separable shape. | **Nested** (2026-12-16). The four-term form is kept in §3.2 as the reference. |
| 2 | Should `bracket` and `weight` be module procedures or internal to `spatial_interp`? | Module-level `pure` procedures, so PR 2 can reuse them per patch and a unit test can call them. | **Module procedures** (2026-12-16). Call overhead has not shown up in past testing. |
| 3 | Should the A4 longitude error suggest a fix for `lon_wrap` seams? | Yes, name `lon_wrap` and the crop in the message. Rotating the axis is a separate issue. | **Yes** (2026-12-16). |
| 4 | Data-file line for the switch: integer code or keyword? | Integer, matching the surrounding positional lines. The Python side owns the names. | **Integer** (2026-12-16): matches the rest of the Fortran input and compares cleanly. |
| 5 | Unit-level bitwise node test (§4.4)? | Optional. It needs a Fortran test driver, which this suite does not have. The regression node test at `rtol=1e-12` plus the W1–W3 review is the practical bar. | **Optional, not planned** (2026-12-16): a Fortran driver is too much to coordinate and maintain for the gain. |

---

## 8. References and provenance

The scheme and its analysis are standard textbook material. Nothing here is
derived from any existing implementation. The algorithms were written from the
mathematics above and the references below.

* Tensor-product ($Q_1$) interpolation and the error bound: P. G. Ciarlet, *The
  Finite Element Method for Elliptic Problems*, North-Holland, 1978, chs. 2–3
  (rectangular $Q_k$ elements and interpolation error). C. de Boor, *A Practical
  Guide to Splines*, rev. ed., Springer, 2001, ch. III (piecewise-linear
  interpolation error).
* 1-D interpolation error formula: K. E. Atkinson, *An Introduction to Numerical
  Analysis*, 2nd ed., Wiley, 1989, §3.1.
* Binary search, invariant and termination: D. E. Knuth, *The Art of Computer
  Programming, Vol. 3: Sorting and Searching*, 2nd ed., Addison-Wesley, 1998,
  §6.2.1.
* Floating-point model, Sterbenz lemma, behaviour of `fma`: N. J. Higham,
  *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM, 2002, ch. 2.
