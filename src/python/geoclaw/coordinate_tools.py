#!/usr/bin/env python
# encoding: utf-8
r"""
Format- and product-neutral coordinate helpers for GeoClaw input.

This module holds the longitude/geometry primitives that are shared by *all*
input products (topography, moving topography / dtopo, and gridded met forcing)
and *all* file formats (ASCII types 1/2/3 and NetCDF type 4).  Keeping them here
-- rather than in ``netcdf_utils`` -- gives every path a single implementation
to import, so the antimeridian-wrap logic is never copied per format.

Contents
--------
is_geographic_lon
    Decide whether an x axis is a geographic longitude (so the +/-360 wrap is
    meaningful) or a projected / Cartesian axis (which never wraps).
_compute_lon_entries
    Pure geometry: given a file's longitude span and a requested domain span,
    return the ``(file_crop_min, file_crop_max, lon_offset)`` tuples needed to
    cover the domain -- one tuple normally, two when the request straddles the
    file's longitude cut (dateline).
"""

from __future__ import annotations

from typing import Optional

import numpy


#: Round-off allowance where a crop edge meets a grid point, as a fraction of
#: the grid spacing.  A point within ``CROP_TOL * delta`` outside a crop edge
#: counts as on it, so a crop written on a grid line keeps that line even when
#: the coordinate is rebuilt with round-off (``-99.50000000000003`` for a crop
#: at ``-99.5``).  It guards round-off only and does not move crop edges.
#: Fortran uses the same value (``CROP_TOL`` in src/2d/shallow/topo_module.f90);
#: tests/test_crop_tolerance.py checks they agree.  See
#: dev/design/topo_input_roadmap.md §2.8.
CROP_TOL = 1.0e-6


# Length unit strings (lower-cased) on an x axis that mark it as a projected /
# rectilinear (non-geographic) grid, for which the 0-360 longitude wrap is
# meaningless and must be skipped.  Detection defaults to geographic; only
# positive evidence (these units, a projection standard_name, or values
# outside the plausible degree range) disables the wrap.
_PROJECTED_LENGTH_UNITS: frozenset[str] = frozenset({
    'm', 'meter', 'meters', 'metre', 'metres',
    'km', 'kilometer', 'kilometers', 'kilometre', 'kilometres',
})
_PROJECTED_STANDARD_NAMES: frozenset[str] = frozenset({
    'projection_x_coordinate', 'projection_y_coordinate',
})

# Positive evidence (lower-cased) that an x axis IS geographic longitude: CF
# degree units or a longitude standard_name.  Used to distinguish a file that is
# *definitely* geographic from one that merely lacks metadata (the ambiguous
# default) -- the coordinate-system gate only hard-errors on positive evidence.
_GEOGRAPHIC_LON_UNITS: frozenset[str] = frozenset({
    'degrees_east', 'degree_east', 'degrees_e', 'degree_e', 'degreese',
    'degrees', 'degree', 'degrees_north', 'degree_north',  # generic degree axes
})
_GEOGRAPHIC_STANDARD_NAMES: frozenset[str] = frozenset({
    'longitude', 'grid_longitude',
})


def classify_lon_axis(
    units: Optional[str] = None,
    std_name: Optional[str] = None,
    lon_min: Optional[float] = None,
    lon_max: Optional[float] = None,
) -> str:
    """Classify an x axis as ``'projected'``, ``'geographic'``, or ``'unknown'``.

    Only *positive* evidence promotes an axis out of ``'unknown'``:
      - ``'projected'`` -- a length unit (``m``/``km``), a projection
        ``standard_name``, or coordinate values outside the plausible degree
        range ``[-360, 360]``.
      - ``'geographic'`` -- a CF degree unit or a longitude ``standard_name``.

    An axis with no such metadata (e.g. an ASCII file, or a small unit-less
    Cartesian grid) is ``'unknown'``.  This three-way result lets the
    coordinate-system gate (:func:`resolve_wrap`) hard-error only on a genuine,
    positively-evidenced conflict and never on an ambiguous default.
    """
    u = str(units or '').strip().lower()
    s = str(std_name or '').strip().lower()
    if (u in _PROJECTED_LENGTH_UNITS
            or s in _PROJECTED_STANDARD_NAMES
            or (lon_min is not None and lon_min < -360.0 - 1e-6)
            or (lon_max is not None and lon_max > 360.0 + 1e-6)):
        return 'projected'
    if u in _GEOGRAPHIC_LON_UNITS or s in _GEOGRAPHIC_STANDARD_NAMES:
        return 'geographic'
    return 'unknown'


def is_geographic_lon(
    lon_min: float,
    lon_max: float,
    units: Optional[str] = None,
    std_name: Optional[str] = None,
) -> bool:
    """Return True if an x axis should be treated as geographic longitude.

    The axis is assumed geographic unless there is positive evidence it is a
    projected / Cartesian (e.g. beta-plane) grid: a length unit (``m``/``km``),
    a projection ``standard_name``, or coordinate values outside the plausible
    degree range ``[-360, 360]``.  Antimeridian wrapping (+/-360) is only ever
    applied when this returns True; a Cartesian grid is left untouched.

    ``units``/``std_name`` are optional (ASCII files carry no such metadata);
    when omitted, only the coordinate-magnitude test applies.
    """
    return classify_lon_axis(units, std_name, lon_min, lon_max) != 'projected'


def resolve_wrap(coordinate_system: Optional[int], nature: str) -> bool:
    """Decide whether antimeridian wrapping is allowed, gated on the run's
    ``coordinate_system`` -- the single authority (GeoClaw ``geodata``:
    ``1`` = Cartesian/meters, ``2`` = lon-lat sphere).

    *nature* is the file x-axis classification from :func:`classify_lon_axis`.

    Returns ``allow_wrap``.  Raises ``ValueError`` on a genuine mismatch (a
    positively geographic file under a Cartesian run, or a positively projected
    file under a geographic run) -- symmetric, per the design decision that
    mixing coordinate systems is always a setup error.

    ``coordinate_system is None`` means the run's system is unknown at this call
    site (e.g. the Python early-check was not wired a value); wrapping then
    falls back to the per-file heuristic (geographic unless positively
    projected), preserving legacy behavior with no cross-check.
    """
    if coordinate_system == 1:      # Cartesian / UTM: never wrap.
        if nature == 'geographic':
            raise ValueError(
                "Coordinate-system mismatch: a geographic (lon/lat) input file "
                "was supplied for a Cartesian run (geodata.coordinate_system == "
                "1). Longitude wrapping is disabled for Cartesian coordinates; "
                "use a projected input file or set coordinate_system = 2.")
        return False
    if coordinate_system == 2:      # lon-lat sphere: wrapping is meaningful.
        if nature == 'projected':
            raise ValueError(
                "Coordinate-system mismatch: a projected/Cartesian input file "
                "was supplied for a geographic run (geodata.coordinate_system == "
                "2). Use a lon/lat input file or set coordinate_system = 1.")
        return True
    # Unknown coordinate_system: legacy per-file behavior, no cross-check.
    return nature != 'projected'


def _compute_lon_entries(
    file_lon_min: float,
    file_lon_max: float,
    domain_lon_min: float,
    domain_lon_max: float,
    max_gap: float = 1e-10,
    allow_wrap: bool = True,
) -> list[tuple[float, float, float]]:
    """
    Compute (file_crop_min, file_crop_max, lon_offset) tuples needed to cover
    [domain_lon_min, domain_lon_max] from a file with lons in
    [file_lon_min, file_lon_max].

    lon_offset is the scalar added to file coordinates to produce domain
    coordinates: x_domain = x_file + lon_offset.  For NetCDF this is the
    descriptor ``lon_wrap_offset``; for ASCII it is folded into ``x_shift``.

    Returns 1 tuple if a single offset suffices, 2 tuples if the domain
    straddles the file's cut point.

    max_gap controls how much under-coverage is tolerated.  The default
    (1e-10) is tight enough to catch genuine gaps.  Pass the file's grid
    spacing to allow for the half-cell gap at the dateline that near-global
    files (e.g. GEBCO) have between their last and first longitude columns.

    allow_wrap enables the +/-360 wrap candidate offsets (the default, for a
    geographic longitude axis).  Pass False for a non-geographic x axis
    (projected meters, etc.), which never wraps: only the identity offset 0
    is considered.

    Raises ValueError if the file cannot cover the requested domain even
    with all candidate offsets, or if the remaining uncovered gap exceeds
    max_gap.
    """
    candidate_offsets = [0.0, 360.0, -360.0] if allow_wrap else [0.0]
    entries: list[tuple[float, float, float]] = []
    total_coverage = 0.0

    for offset in candidate_offsets:
        shifted_min = file_lon_min + offset
        shifted_max = file_lon_max + offset
        intersect_min = max(domain_lon_min, shifted_min)
        intersect_max = min(domain_lon_max, shifted_max)
        width = intersect_max - intersect_min
        if width > 1e-10:
            file_crop_min = intersect_min - offset
            file_crop_max = intersect_max - offset
            # Clamp to file extent (guards against floating-point overshoot)
            file_crop_min = max(file_crop_min, file_lon_min)
            file_crop_max = min(file_crop_max, file_lon_max)
            entries.append((file_crop_min, file_crop_max, offset))
            total_coverage += width

    if not entries:
        raise ValueError(
            f"File longitude range [{file_lon_min}, {file_lon_max}] cannot cover "
            f"domain [{domain_lon_min}, {domain_lon_max}] with candidate offsets "
            f"{candidate_offsets}."
        )

    # One-sided check: overcoverage is harmless; under-coverage beyond max_gap
    # indicates that the file genuinely cannot cover the requested domain.
    gap = (domain_lon_max - domain_lon_min) - total_coverage
    if gap > max_gap:
        raise ValueError(
            f"File longitudes [{file_lon_min}, {file_lon_max}] cannot "
            f"cover requested domain [{domain_lon_min}, {domain_lon_max}]. "
            f"Gap of {gap:.6f} degrees exceeds tolerance {max_gap:.6f}."
        )

    return entries


class EmptyCropWindow(ValueError):
    r"""A crop request overlaps the coordinate range but contains no grid point.

    Distinct from a genuine non-overlap (which :func:`crop_indices` reports by
    returning ``None``, and whose callers have a documented full-file
    fall-back): a window narrower than one cell, falling strictly between two
    grid points, is never what the user meant, so it is raised rather than
    quietly widened.  Subclasses ``ValueError`` so existing ``except
    ValueError`` handling is unaffected; callers that can add axis names or
    grid spacings to the message catch it and re-raise.
    """


class EmptyAlignedCropWindow(EmptyCropWindow):
    r"""A crop request holds grid points, but none on the aligned coarse lattice.

    Raised by :func:`crop_indices` when coarsening with ``align`` moves the
    start of the window past its end.  A subclass of :class:`EmptyCropWindow`
    so callers that only care that the window is empty need not distinguish
    it; callers that word their own message can.
    """


def crop_indices(coords, lo, hi, delta, coarsen=1, buffer=0, align=None):
    r"""Half-open slice bounds ``(lower, upper)`` for a 1-D crop + coarsen.

    ``coords[lower:upper:coarsen]`` is the cropped, coarsened, buffered,
    align-adjusted lattice covering the inclusive request ``[lo, hi]``.  This is
    the single index-window implementation shared by the topography and moving-
    topography (dtopo) crop paths, for both ASCII and NetCDF products.

    :Input:
     - *coords* (ndarray) - 1-D ascending coordinate array with uniform spacing.
     - *lo*, *hi* (float) - inclusive requested crop bounds (domain coords),
       with a :data:`CROP_TOL` round-off allowance.
     - *delta* (float) - grid spacing of *coords* (``coords[1] - coords[0]``).
     - *coarsen* (int) - coarsening (subsampling) factor; 1 = none.
     - *buffer* (int) - integer number of grid points to keep on each side (NOT
       a coordinate distance).  Scaled by *coarsen* so it counts points on the
       original, pre-coarsen lattice.
     - *align* (float or None) - alignment target for coarsening; when given and
       ``coarsen > 1`` the low index is shifted so ``(coords[lower] - align) /
       (delta*coarsen)`` is as close to an integer as the lattice allows.

    Returns ``(lower, upper)`` (Python ints, half-open) or ``None`` when
    ``[lo, hi]`` does not overlap *coords* -- callers preserve their own
    "does not overlap" handling.

    :Raises:
     - :class:`EmptyCropWindow` when ``[lo, hi]`` lies inside the coordinate
       range but between two grid points, so the window is empty; or when
       coarsening with *align* and no point of the aligned coarse lattice
       falls inside ``[lo, hi]``.
    """
    coords = numpy.asarray(coords)
    n = len(coords)
    tol = CROP_TOL * abs(delta)
    try:
        lower = (coords >= lo - tol).nonzero()[0][0]
        upper = (coords <= hi + tol).nonzero()[0][-1]
    except IndexError:
        return None
    if upper < lower:
        raise EmptyCropWindow(
            f"crop bounds [{lo}, {hi}] lie between grid points and contain no "
            f"data: the grid spacing is {delta}. Widen the crop to at least "
            f"one cell, or use buffer= to include the surrounding points.")

    delta_new = delta * coarsen

    # Shift the low index for alignment when coarsening (mirrors the original
    # Topography.crop math: search the first `coarsen` points for the
    # best-aligned start, then trim the high index to a whole coarsen stride).
    # Candidates past the end of the array are extrapolated rather than
    # indexed, so a window near the upper edge cannot IndexError; any window
    # wider than `coarsen` points sees exactly the original values.
    if (coarsen > 1) and (align is not None):
        vs = numpy.array([coords[lower + i] if lower + i < n
                          else coords[lower] + i * delta
                          for i in range(coarsen)])
        offsets = (vs - align) / delta_new
        offsets_frac = offsets - numpy.round(offsets)
        ioffset = numpy.argmin(abs(offsets_frac))
        if lower + ioffset > upper:
            # The aligned coarse lattice has no point inside [lo, hi]; slicing
            # from the shifted start would give an empty (inverted) window.
            raise EmptyAlignedCropWindow(
                f"crop bounds [{lo}, {hi}] contain no point of the coarsened "
                f"lattice (spacing {delta_new}, aligned to {align}). Widen the "
                f"crop to at least {coarsen} grid points, or change align.")
        lower = lower + ioffset
        upper = upper - numpy.remainder(upper - lower, coarsen)

    # Buffer (integer grid-point count), clamped to the array limits.
    lower = numpy.maximum(0, lower - buffer * coarsen)
    upper = numpy.minimum(n - 1, upper + buffer * coarsen) + 1

    return int(lower), int(upper)


def axis_file_slice(coord_full, descending, lo, hi, step, n):
    r"""Map an ascending window ``[lo:hi:step]`` to a positive-stride slice.

    Used by every NetCDF input reader: :func:`crop_indices` returns bounds into
    an *ascending* view of a file axis, but NetCDF/xarray lazy indexing requires
    a **positive** step into the *file-order* axis.  For an axis stored
    descending (e.g. latitude N->S), the ascending sample indices
    ``lo, lo+step, ..., lo+(m-1)*step`` map to file indices ``n-1-(that)``, whose
    minimum is ``f0``; reading ``slice(f0, f0+m*step, step)`` returns those same
    ``m`` samples in file (descending) order, to be flipped to ascending in
    memory afterward.

    Returns ``(file_slice, coord_subset, flip)`` where
    ``coord_subset == coord_full[file_slice]`` and ``flip`` is True when the
    subset (and the corresponding data axis) must be reversed to be ascending.
    """
    if not descending:
        sl = slice(lo, hi, step)
        return sl, coord_full[sl], False
    m = len(range(lo, hi, step))
    f0 = n - 1 - (lo + (m - 1) * step)
    sl = slice(f0, f0 + m * step, step)
    return sl, coord_full[sl], True


# ---------------------------------------------------------------------------
# Per-file input recipes (clawpack/geoclaw#768, dev/design/topo_recipe.md)
# ---------------------------------------------------------------------------

def _as_int_count(name, value, minimum):
    """Return *value* as an int >= *minimum*, refusing non-integral values."""
    try:
        as_float = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be an integer, got {value!r}") from None
    if not numpy.isfinite(as_float) or as_float != int(as_float):
        raise ValueError(f"{name} must be an integer, got {value!r}")
    if int(as_float) < minimum:
        raise ValueError(f"{name} must be >= {minimum}, got {value!r}")
    return int(as_float)


def _as_floats(name, value, n):
    """Return *value* as a list of *n* finite floats."""
    try:
        vals = [float(v) for v in value]
    except (TypeError, ValueError):
        raise ValueError(
            f"{name} must be {n} numbers, got {value!r}") from None
    if len(vals) != n or not all(numpy.isfinite(vals)):
        raise ValueError(f"{name} must be {n} finite numbers, got {value!r}")
    return vals


class CheckedSettings:
    r"""Checks shared by every input description: ``InputRecipe`` (topo and
    dtopo) and ``met.gridded.GriddedMetForcing``.

    Setting an attribute runs ``_check_<name>`` when the class defines one, so
    a value is checked when it is set rather than when a file is written.  The
    shared checks are ``crop_extent`` and ``x_shift``/``y_shift``.  A class
    using this lists its fields in ``__slots__``, so a name that is not one of
    them (``crop_exent``) raises ``AttributeError`` instead of being stored.
    """

    __slots__ = ()

    #: Whether a crop written across the antimeridian in continuous
    #: coordinates is split at the seam (topo and dtopo, not met).  Only
    #: changes the advice in the descending-longitude error.
    _crop_splits_at_seam = False

    def __setattr__(self, name, value):
        check = getattr(self, f'_check_{name}', None)
        if check is not None:
            value = check(value)
        object.__setattr__(self, name, value)

    def _check_crop_extent(self, value):
        if value is None:
            return None
        vals = _as_floats('crop_extent', value, 4)
        x1, x2, y1, y2 = vals
        if x1 >= x2:
            where = f" for {self.path}" if getattr(self, 'path', None) else ""
            if self._crop_splits_at_seam:
                advice = (
                    f" To cross the antimeridian, write the crop in "
                    f"continuous coordinates instead -- [{x1 - 360.0}, {x2}] "
                    f"for this one -- which is split across the seam "
                    f"automatically. A descending pair has no such reading "
                    f"and would produce an empty grid in Fortran with no "
                    f"error.")
            else:
                advice = (" The crop must increase in both coordinates.")
            raise ValueError(
                f"crop_extent {vals}{where} is descending in longitude."
                + advice)
        if y1 >= y2:
            raise ValueError(
                f"crop_extent {vals}: y1 must be less than y2 (the crop must "
                f"increase in both coordinates).")
        return vals

    @staticmethod
    def _check_x_shift(value):
        return float(value)

    _check_y_shift = _check_x_shift


class InputRecipe(CheckedSettings):
    r"""A file plus the settings ``setrun.py`` uses to turn it into what
    Fortran loads.  Base class of ``topotools.TopoFile`` and
    ``dtopotools.DTopoFile``; it holds no data arrays.

    Build one with keywords, ``TopoFile(path, 4, crop_extent=[...])``, or by
    setting attributes after ``TopoFile()``; the two give equal objects.
    Every value is checked when it is set, and a name that is not a setting
    (``crop_exent``) raises ``AttributeError`` instead of being stored.

    Settings (all in domain coordinates, i.e. after ``x_shift``/``y_shift``):

    - ``crop_extent`` -- ``[x1, x2, y1, y2]`` with ``x1 < x2`` and ``y1 < y2``,
      or ``None`` for the whole file.
    - ``coarsen`` -- integer subsampling factor, ``>= 1``.
    - ``buffer`` -- grid points kept outside the crop on each side, ``>= 0``.
    - ``align`` -- ``[x, y]`` the coarsened lattice passes through, or ``None``.
    - ``x_shift``, ``y_shift``, ``z_shift`` -- added to the file's coordinates
      and values.
    - ``negate_z`` -- flip the sign of the values (applied before ``z_shift``).
    - ``assume_units`` -- netCDF only (type 4): the vertical unit of a file
      whose elevation/deformation variable has no ``units`` attribute, treated
      as if the file declared it.  ``'m'`` states the default and silences the
      missing-units warning; a recognized length unit such as ``'cm'`` or
      ``'km'`` is converted.  A declared ``units`` attribute always wins.
      ``None`` (the default) assumes meters with a warning.  Setting it on an
      ASCII entry raises, since ASCII is always read as meters and Fortran
      applies no conversion to it.  See ``dev/design/units_policy.md``.

    ``datum`` (e.g. ``'NAVD88'``) is informational: the vertical datum of the
    file's values.  It is not passed to ``read()`` and not written to the
    ``.data`` file; ``TopographyData.write``/``DTopoData.write`` warn when the
    listed files declare different datums.

    See ``topotools.Topography`` ("Region terminology") for how the windows
    fit together.
    """

    #: Name of the type field: ``topo_type`` or ``dtopo_type``.
    _type_field = None

    _crop_splits_at_seam = True

    _settings = ('crop_extent', 'coarsen', 'buffer', 'align',
                 'x_shift', 'y_shift', 'z_shift', 'negate_z', 'assume_units')
    _defaults = dict(crop_extent=None, coarsen=1, buffer=0, align=None,
                     x_shift=0.0, y_shift=0.0, z_shift=0.0, negate_z=False,
                     assume_units=None)

    __slots__ = ('path', 'datum') + _settings

    def __init__(self, path=None, file_type=None, datum=None, **settings):
        unknown = set(settings) - set(self._settings)
        if unknown:
            raise TypeError(
                f"{type(self).__name__}() got unexpected keyword argument(s) "
                f"{', '.join(sorted(unknown))}; the settings are "
                f"{', '.join(self._settings)}")
        self.path = path
        self.datum = datum
        setattr(self, self._type_field, file_type)
        for name in self._settings:
            setattr(self, name, settings.get(name, self._defaults[name]))

    def _fields(self):
        return ('path', self._type_field, 'datum') + self._settings

    @staticmethod
    def _check_path(value):
        if value is None:
            return None
        import os
        return os.fspath(value)

    def _check_type_value(self, value):
        if value is None:
            return None
        return _as_int_count(self._type_field, value, minimum=-10**6)

    @staticmethod
    def _check_coarsen(value):
        return _as_int_count('coarsen', value, minimum=1)

    @staticmethod
    def _check_buffer(value):
        return _as_int_count('buffer', value, minimum=0)

    @staticmethod
    def _check_align(value):
        if value is None:
            return None
        return _as_floats('align', value, 2)

    @staticmethod
    def _check_z_shift(value):
        return float(value)

    @staticmethod
    def _check_negate_z(value):
        return bool(value)

    @staticmethod
    def _check_assume_units(value):
        if value is None:
            return None
        from clawpack.geoclaw import netcdf_utils as _ncutils
        from clawpack.geoclaw.units import units as _units
        if not isinstance(value, str) or not value.strip():
            raise ValueError(
                f"assume_units must be a unit string such as 'm', got "
                f"{value!r}")
        # Refused here rather than at write time: only a vertical length can
        # stand in for a missing elevation/deformation unit ('lat-long' is a
        # horizontal length in the units table, not a vertical one).
        vertical = [u for u in _units['length'] if u != 'lat-long']
        if not (_ncutils._unit_matches_contract(value, 'm')
                or _ncutils._normalize_cf_unit(value) in vertical):
            raise ValueError(
                f"assume_units {value!r} is not a length unit GeoClaw "
                f"recognizes; use one of {', '.join(vertical)}.")
        return value

    def _check_assume_units_type(self, file_type):
        """Refuse ``assume_units`` on a file that is not netCDF (type 4).

        *file_type* is the entry's type once it is known (set, or inferred
        from the extension).  ASCII is always read as meters and topo.data
        carries no scale factor for it, so the setting could not reach
        Fortran and ``read()`` would disagree with what the run loads.
        """
        if (self.assume_units is not None and file_type is not None
                and abs(int(file_type)) != 4):
            raise ValueError(
                f"assume_units is set for {self.path}, but it applies only "
                f"to netCDF files ({self._type_field}=4); an ASCII file is "
                f"always read as meters. Convert the file to meters, or to "
                f"netCDF, instead.")

    def settings(self):
        """The settings as a dict, ready to pass as keywords to ``read()``."""
        return {name: getattr(self, name) for name in self._settings}

    def __eq__(self, other):
        if type(other) is not type(self):
            return NotImplemented
        return all(getattr(self, f) == getattr(other, f)
                   for f in self._fields())

    __hash__ = None

    def __repr__(self):
        parts = [repr(self.path), repr(getattr(self, self._type_field))]
        parts += [f"{n}={getattr(self, n)!r}" for n in self._settings
                  if getattr(self, n) != self._defaults[n]]
        if self.datum is not None:
            parts.append(f"datum={self.datum!r}")
        return f"{type(self).__name__}({', '.join(parts)})"
