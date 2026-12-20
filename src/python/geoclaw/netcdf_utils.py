#!/usr/bin/env python
# encoding: utf-8
r"""
NetCDF utilities for GeoClaw NetCDF input.

Provides inspector classes that inspect NetCDF files for coordinate
metadata, unit consistency, and fill values without loading data arrays.
The inspectors produce metadata dataclasses consumed by DescriptorWriter
(not yet implemented — pending confirmation of Fortran topo.data parser).

Classes
-------
NetCDFInspector
    Base class: opens a file, discovers coordinate variables, detects lon/lat
    conventions, resolves fill value, validates crop bounds.

TopoInspector(NetCDFInspector)
    Adds bathymetry-specific checks: fill values within crop region (fatal),
    unit verification against GEOCLAW_NETCDF_UNITS['topo'].

MetInspector(NetCDFInspector)
    Adds met-forcing checks: multi-variable grid/time consistency, unit
    verification and conversion to contract units, CF time -> seconds offset,
    ensemble dimension detection.

CFNormalizer
    Standalone utility: renames coordinates to CF standard names, adds/fixes
    standard_name / axis / units / _FillValue attributes, resolves
    _FillValue vs missing_value conflicts. Does not resample or reproject.

Metadata dataclasses
--------------------
FileMetadata, TopoMetadata, MetVariableInfo, MetMetadata
"""

from __future__ import annotations

import contextlib
import dataclasses
import importlib.util
import re
import warnings
from pathlib import Path
from typing import Optional

import numpy as np
import xarray as xr

from clawpack.geoclaw.units import GEOCLAW_NETCDF_UNITS, convert as units_convert
from clawpack.geoclaw.coordinate_tools import (
    is_geographic_lon,
    classify_lon_axis,
    resolve_wrap,
    _compute_lon_entries,
    _PROJECTED_LENGTH_UNITS,
    _PROJECTED_STANDARD_NAMES,
)


# ---------------------------------------------------------------------------
# CF unit alias table
# Maps CF-style unit strings to the abbreviations understood by units.convert()
# ---------------------------------------------------------------------------

# For each contract role, the set of CF unit strings that mean "already correct"
_CONTRACT_UNIT_CF_ALIASES: dict[str, frozenset[str]] = {
    'm':   frozenset({'m', 'meter', 'meters', 'metre', 'metres'}),
    'm/s': frozenset({'m/s', 'm s-1', 'meters per second', 'metres per second',
                      'meter per second', 'metre per second', 'm s**-1'}),
    'Pa':  frozenset({'Pa', 'pa', 'pascal', 'pascals', 'Pascal', 'Pascals',
                      'N/m2', 'N m-2', 'kg m-1 s-2'}),
    's':   frozenset({'s', 'sec', 'second', 'seconds'}),
}

# Maps CF unit strings to units.py abbreviations for conversion
_CF_TO_UNITS_PY: dict[str, str] = {
    # length
    'm': 'm', 'meter': 'm', 'meters': 'm', 'metre': 'm', 'metres': 'm',
    'cm': 'cm', 'centimeter': 'cm', 'centimeters': 'cm',
    'km': 'km', 'kilometer': 'km', 'kilometers': 'km',
    'kilometre': 'km', 'kilometres': 'km',
    'ft': 'ft', 'feet': 'ft', 'foot': 'ft',
    # speed
    'm/s': 'm/s', 'm s-1': 'm/s', 'm s**-1': 'm/s',
    'meters per second': 'm/s', 'metres per second': 'm/s',
    'knots': 'knots', 'kt': 'knots', 'kts': 'knots',
    'km/h': 'km/h', 'km h-1': 'km/h',
    'mph': 'mph',
    # pressure
    'Pa': 'Pa', 'pa': 'Pa', 'pascal': 'Pa', 'pascals': 'Pa',
    'hPa': 'hPa', 'hectopascal': 'hPa', 'hectopascals': 'hPa',
    'mbar': 'mbar', 'mb': 'mbar', 'millibar': 'mbar', 'millibars': 'mbar',
    # time
    's': 's', 'sec': 's', 'second': 's', 'seconds': 's',
    'min': 'min', 'minute': 'min', 'minutes': 'min',
    'h': 'h', 'hr': 'h', 'hour': 'h', 'hours': 'h',
    'days': 'days', 'day': 'days',
}


# ``_PROJECTED_LENGTH_UNITS`` / ``_PROJECTED_STANDARD_NAMES`` and the geographic
# vs projected longitude test (``is_geographic_lon``) now live in
# ``coordinate_tools`` so that every input path (topo/dtopo/met, ASCII/NetCDF)
# shares one implementation.  They are imported above and re-exported here for
# backward compatibility.


#: Case-folded views of the tables above, built once.  Matching is
#: case-insensitive because CF files in the wild write "Meters", "KM" and
#: "Kilometres", and rejecting those means rejecting a *correct* declaration --
#: the one thing the policy asks users to provide.  The tables stay explicit
#: (rule 4 still refuses anything not listed); only the lookup is relaxed.
_CF_TO_UNITS_PY_FOLDED: dict[str, str] = {
    k.casefold(): v for k, v in _CF_TO_UNITS_PY.items()
}
_CONTRACT_UNIT_CF_ALIASES_FOLDED: dict[str, frozenset[str]] = {
    contract: frozenset(a.casefold() for a in aliases)
    for contract, aliases in _CONTRACT_UNIT_CF_ALIASES.items()
}


def _normalize_cf_unit(cf_unit: str) -> Optional[str]:
    """Return the units.py abbreviation for *cf_unit*, or None if unknown."""
    return _CF_TO_UNITS_PY_FOLDED.get(cf_unit.strip().casefold())


def _unit_matches_contract(cf_unit: str, contract_unit: str) -> bool:
    """Return True if *cf_unit* is equivalent to *contract_unit*."""
    aliases = _CONTRACT_UNIT_CF_ALIASES_FOLDED.get(contract_unit, frozenset())
    return cf_unit.strip().casefold() in aliases


# units.py time-unit abbreviations (the canonical forms _CF_TO_UNITS_PY maps
# time strings onto): used to validate that a bare time-axis units attribute
# really is a duration before scaling it to seconds.
_TIME_UNIT_ABBREVS: frozenset[str] = frozenset({'s', 'min', 'h', 'days'})


def _units_scale(cf_unit: str, contract: str) -> float:
    """Multiplicative factor converting a value in *cf_unit* to *contract*.

    Returns 1.0 when *cf_unit* is a recognized alias of *contract* (no
    conversion needed).  Assumes *cf_unit* has already been validated as
    convertible (see NetCDFInspector._check_units); raises ValueError if it
    cannot be normalized, as a defensive guard.
    """
    if _unit_matches_contract(cf_unit, contract):
        return 1.0
    canonical = _normalize_cf_unit(cf_unit)
    if canonical is None:
        raise ValueError(
            f"Cannot compute a scale factor for units '{cf_unit}' -> "
            f"'{contract}': unit not recognized."
        )
    return float(units_convert(1.0, canonical, contract))


def _cf_time_units_to_seconds_factor(cf_unit: str) -> float:
    """Multiplicative factor converting a value in *cf_unit* to seconds.

    *cf_unit* must be a bare CF duration unit (``seconds``, ``minutes``,
    ``hours``, ``days`` and their aliases).  Raises ValueError if it is not a
    recognized time unit -- callers must never silently assume seconds for an
    unrecognized or non-time unit string.
    """
    canonical = _normalize_cf_unit(cf_unit)
    if canonical is None or canonical not in _TIME_UNIT_ABBREVS:
        raise ValueError(
            f"Unrecognized time units {cf_unit!r}; expected a CF duration unit "
            f"such as 'seconds', 'minutes', 'hours', or 'days'."
        )
    return float(units_convert(1.0, canonical, 's'))


def _units_attr(var) -> Optional[str]:
    """A variable's 'units' attribute exactly as stored, or None."""
    raw = var.encoding.get('units') or var.attrs.get('units')
    return str(raw) if raw else None


def _parse_cf_date(text: str, where: str, path) -> 'pd.Timestamp':
    """A CF reference date (or a time_reference) as a naive UTC Timestamp."""
    import pandas as pd
    try:
        ts = pd.Timestamp(text.strip())
    except (ValueError, TypeError) as exc:
        raise ValueError(
            f"Cannot read the date {text!r} ({where}) for '{path}'.") from exc
    if ts.tzinfo is not None:
        ts = ts.tz_convert('UTC').tz_localize(None)
    return ts


# Descriptor lines after each type-4 entry's settings, in the order Fortran
# reads them (roadmap §2.8): names, unit conversions next to the attribute
# they came from, and choices about the simulation -- never values derived
# from the file's data.
TOPO_DESCRIPTOR_KEYS = ('nc_var_name', 'nc_x_name', 'nc_y_name', 'nc_units',
                        'nc_scale_factor', 'nc_fill_value', 'nc_fill_action')
DTOPO_DESCRIPTOR_KEYS = ('nc_var_name', 'nc_x_name', 'nc_y_name',
                         'nc_time_name', 'nc_units', 'nc_scale_factor',
                         'nc_time_units', 'nc_time_scale', 'nc_time_offset')


# ---------------------------------------------------------------------------
# Magnitude sanity check
# ---------------------------------------------------------------------------
# After units are resolved to contract units (via scale_factor), the field can
# still be physically wrong -- e.g. pressure mislabeled 'Pa' but really hPa,
# elevation in feet, or an absurd wind speed.  These bounds catch that final
# class of silent-wrong.  Only the unambiguous pressure ~1000x gap is
# auto-corrected; everything else that is implausible hard-errors, because the
# correction (feet vs meters, knots vs m/s) is ambiguous at plausible
# magnitudes.  Tune as module constants; keep them conservative.

# topo elevation, meters (Challenger Deep ~-10935, Everest ~8849)
_ELEV_MIN_M, _ELEV_MAX_M = -11000.0, 9000.0
# surface pressure, Pa (record low ~870 hPa = 87000 Pa; strong high ~1085 hPa)
_PRESSURE_MIN_PA, _PRESSURE_MAX_PA = 8.0e4, 1.1e5
# hPa/mbar -> Pa auto-correct factor (the only unambiguous magnitude fix)
_PRESSURE_HPA_FACTOR = 100.0
# |wind| above this (m/s) is physically absurd (~430 km/h)
_WIND_MAX_ABS = 120.0


def _check_magnitude(role: str, vmin: float, vmax: float,
                     var_name: str = '', path: str = '') -> float:
    """Sanity-check a resolved field's extrema; return an extra scale factor.

    *vmin*/*vmax* are the field's minimum and maximum **after** the unit
    ``scale_factor`` has been applied (NaNs must be pre-filtered).  Returns a
    further multiplicative correction (1.0 when none is needed):

    * ``topo`` -- raise if the elevation range is implausible (no auto-correct;
      feet-vs-meters is ambiguous at moderate elevations).
    * ``wind_u`` / ``wind_v`` -- raise if ``|wind|`` is absurd (never
      auto-correct; knots-vs-m/s cannot be told apart by magnitude).
    * ``pressure`` -- return 1.0 when already plausible; a field maxing at
      ~10^3 is unmistakably hPa/mbar (~1000x gap), so warn and return 100.0;
      still implausible after that -> raise.

    Roles without a defined check (e.g. dtopo deformation) return 1.0.
    """
    where = (f" on variable '{var_name}'" if var_name else "") + \
            (f" in '{path}'" if path else "")

    if role == 'topo':
        if vmax > _ELEV_MAX_M or vmin < _ELEV_MIN_M:
            raise ValueError(
                f"Elevation{where} has an implausible range "
                f"[{vmin:g}, {vmax:g}] m; expected roughly "
                f"[{_ELEV_MIN_M:g}, {_ELEV_MAX_M:g}] m.  Check the 'units' "
                f"attribute (e.g. feet vs meters) -- GeoClaw will not guess."
            )
        return 1.0

    if role in ('wind_u', 'wind_v'):
        if max(abs(vmin), abs(vmax)) > _WIND_MAX_ABS:
            raise ValueError(
                f"Wind{where} has an implausible magnitude "
                f"(range [{vmin:g}, {vmax:g}] m/s); |wind| exceeds "
                f"{_WIND_MAX_ABS:g} m/s.  Check the 'units' attribute -- wind "
                f"magnitude cannot disambiguate knots from m/s, so GeoClaw "
                f"errors rather than guessing."
            )
        return 1.0

    if role == 'pressure':
        if _PRESSURE_MIN_PA <= vmin and vmax <= _PRESSURE_MAX_PA:
            return 1.0
        corrected_min = vmin * _PRESSURE_HPA_FACTOR
        corrected_max = vmax * _PRESSURE_HPA_FACTOR
        if _PRESSURE_MIN_PA <= corrected_min and corrected_max <= _PRESSURE_MAX_PA:
            warnings.warn(
                f"Pressure{where} has a range [{vmin:g}, {vmax:g}] that is "
                f"~1000x below the expected [{_PRESSURE_MIN_PA:g}, "
                f"{_PRESSURE_MAX_PA:g}] Pa; the data are unmistakably hPa/mbar "
                f"mislabeled as Pa, so auto-correcting by "
                f"x{_PRESSURE_HPA_FACTOR:g}.",
                stacklevel=3,
            )
            return _PRESSURE_HPA_FACTOR
        raise ValueError(
            f"Pressure{where} has an implausible range "
            f"[{vmin:g}, {vmax:g}] Pa; expected roughly "
            f"[{_PRESSURE_MIN_PA:g}, {_PRESSURE_MAX_PA:g}] Pa and it is not a "
            f"clean hPa/mbar mislabel.  Check the file's units and values."
        )

    return 1.0


# ---------------------------------------------------------------------------
# Compression encoding for NetCDF writers
# ---------------------------------------------------------------------------

def compression_encoding(compression, chunksizes=None) -> dict:
    """Translate a ``compression`` argument into an xarray encoding fragment.

    GeoClaw's NetCDF writers pass a user-facing ``compression`` option through
    here to build the per-variable ``encoding`` dict for ``to_netcdf``.  netCDF
    zlib compression is transparent to readers (the netCDF-C library, and hence
    the Fortran reader, decompresses on read) and, being chunked, keeps the
    file randomly accessible -- unlike an externally gzipped ``.nc``.

    Parameters
    ----------
    compression : None | bool | int | dict
        * ``None`` / ``False`` -> no compression (empty fragment; files stay
          bit-identical to the uncompressed default).
        * ``True`` -> the recommended default, zlib level 1 with the byte
          ``shuffle`` filter (level 1 captures nearly all the size gain; higher
          levels cost CPU for little more).
        * ``int`` -> zlib at that ``complevel`` (1--9) with ``shuffle``.
        * ``dict`` -> used verbatim (full control, e.g.
          ``{'zlib': True, 'complevel': 4, 'shuffle': False}``).
    chunksizes : tuple, optional
        netCDF chunk shape, applied only when compression is enabled and the
        caller supplies it (zlib requires chunking; a per-time-slice chunk also
        matches how Fortran reads dtopo/met time slices).  A ``dict``
        *compression* that already sets ``chunksizes`` is left untouched.

    Returns
    -------
    dict
        Encoding keys to merge into the variable's ``encoding`` entry.
    """
    if not compression:
        return {}
    if compression is True:
        enc = {'zlib': True, 'complevel': 1, 'shuffle': True}
    elif isinstance(compression, int):  # bool True handled above; False is falsy
        enc = {'zlib': True, 'complevel': int(compression), 'shuffle': True}
    elif isinstance(compression, dict):
        enc = dict(compression)
    else:
        raise ValueError(
            f"compression must be None, a bool, an int complevel, or a dict; "
            f"got {compression!r}."
        )
    if chunksizes is not None and enc.get('zlib'):
        enc.setdefault('chunksizes', tuple(chunksizes))
    return enc


@contextlib.contextmanager
def suppress_netcdf4_shape_warning():
    r"""Silence netCDF4-python's spurious NumPy 2.5 shape-assignment warning.

    ``netCDF4.Variable.__setitem__`` reshapes the incoming array in place via
    ``data.shape = ...`` (see ``netCDF4/_netCDF4.pyx``), which NumPy >= 2.5
    now deprecates in favor of ``np.reshape``. This is entirely internal to
    netCDF4-python (as of 1.7.4, the latest release) and not something callers
    can avoid, so wrap ``var[:] = ...`` assignments in this context manager
    rather than letting the warning leak into test output. Safe to remove
    once netCDF4-python ships a fix upstream.
    """
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="Setting the shape on a NumPy array has been deprecated",
            category=DeprecationWarning,
        )
        yield


# ---------------------------------------------------------------------------
# Metadata dataclasses
# ---------------------------------------------------------------------------

@dataclasses.dataclass
class FileMetadata:
    """Coordinate and convention metadata for a single NetCDF file."""
    source_file: Path
    x_name: str
    y_name: str
    time_name: Optional[str]
    lon_wrap: Optional[int]      # 180 -> [-180,180]; 360 -> [0,360]; None -> non-geographic
    y_increasing: bool           # True if y increases with array index
    dim_order: list[str]         # canonical role names, e.g. ['y', 'x']
    fill_value: Optional[float]  # resolved from _FillValue / missing_value
    crop_bounds: Optional[tuple[float, float, float, float]]  # x0,x1,y0,y1


@dataclasses.dataclass
class TopoMetadata(FileMetadata):
    """FileMetadata plus topo-specific fields."""
    var_name: str
    source_units: str    # units as found in file
    fill_action: str     # 'abort' (only value for topo; fill = fatal)
    lon_wrap_offset: float = 0.0  # scalar Fortran adds to file coords: x_domain = x_file + lon_wrap_offset
    scale_factor: float = 1.0  # multiply elevation by this on read to get meters
    # The variable's 'units' attribute exactly as found (None if absent).
    # Written as nc_units; Fortran compares it with the file and stops if
    # the file changed since make data (roadmap §2.8).
    units_attr: Optional[str] = None


@dataclasses.dataclass
class DTopoMetadata(FileMetadata):
    """FileMetadata plus dtopo-specific fields.

    The time axis stays in the file.  Fortran reads it and computes
    simulation times as ``time_offset + time_scale * raw``; only the
    conversion (and the ``units`` string it came from) goes in dtopo.data.
    ``time_offset`` is None when no time_reference was given: Fortran then
    applies the default from the file (roadmap §2.8): a duration axis is
    used as written; a datetime axis starts at its reference date if the
    time variable has ``geoclaw_time_reference``, else at its first time.
    t0, dt and mt are the same times for Python's own reads.
    """
    var_name: str        # the dZ (deformation) variable
    t0: float            # first time, simulation seconds
    dt: float            # uniform time step, seconds (0.0 when mt == 1)
    mt: int              # number of times
    lon_wrap_offset: float = 0.0  # scalar Fortran adds: x_domain = x_file + offset
    scale_factor: float = 1.0  # multiply deformation by this on read to get meters
    source_units: str = 'm'    # deformation units used (as found or assumed)
    units_attr: Optional[str] = None   # dZ 'units' attribute as found
    time_units: Optional[str] = None   # time 'units' attribute as found
    time_scale: float = 1.0            # seconds per file time unit
    time_offset: Optional[float] = None  # seconds; None = default rule


@dataclasses.dataclass
class MetVariableInfo:
    """Maps one NetCDF variable to its GeoClaw role."""
    var_name: str
    geoclaw_role: str    # 'wind_u', 'wind_v', 'pressure'
    source_units: str    # units as found in file
    scale_factor: float = 1.0  # multiply this variable by this on read (-> contract unit)


@dataclasses.dataclass
class MetMetadata(FileMetadata):
    """FileMetadata plus met-forcing-specific fields."""
    variables: list[MetVariableInfo]
    time_offset: float   # seconds; Fortran adds this to times read from file
    fill_action: str     # 'abort' or 'warn'
    time_scale: float = 1.0  # seconds per file time unit; Fortran multiplies elapsed time by this


# ---------------------------------------------------------------------------
# Base inspector
# ---------------------------------------------------------------------------

def is_remote_url(path) -> bool:
    """True if *path* is a remote URL rather than a local filesystem path.

    Remote OPeNDAP/THREDDS URLs must be kept as strings all the way to xarray.
    Passing one through ``pathlib.Path`` collapses ``"https://"`` to
    ``"https:/"`` and makes it *relative*, and ``os.path.abspath`` then resolves
    that against the cwd -- turning

        https://www.ngdc.noaa.gov/thredds/dodsC/.../ETOPO_2022.nc

    into

        /your/run/directory/https:/www.ngdc.noaa.gov/thredds/.../ETOPO_2022.nc

    which fails as a baffling FileNotFoundError naming a path the user never
    typed.  This was fixed once inside the NetCDF reader (PR #726); the same
    trap exists anywhere a path is normalized, so the test lives here and is
    shared rather than repeated.

    The regex is anchored on a URL scheme followed by "//", which excludes
    Windows drive letters like ``C:\\data\\topo.nc`` (no "//").  It matches
    any scheme, ``file://`` included -- that one is local, but it is still not
    a path the Fortran reader can open, so callers that reject remote sources
    should reject it too.
    """
    return (isinstance(path, str)
            and re.match(r"^[A-Za-z][A-Za-z0-9+.-]*://", path) is not None)


class NetCDFInspector:
    """
    Open a NetCDF file and inspect its coordinate metadata.

    No data arrays are loaded; only coordinate values and variable attributes
    are accessed.  Dask-lazy chunking is enabled so that any accidental
    downstream `.compute()` calls are bounded.

    Parameters
    ----------
    path : str or Path
        Path to the NetCDF file.
    crop_bounds : tuple of four floats, optional
        (lon_min, lon_max, lat_min, lat_max) in the same convention as the
        file.  When provided, bounds are validated against file extent.
    """

    def __init__(
        self,
        path: str | Path,
        crop_bounds: Optional[tuple[float, float, float, float]] = None,
        buffer: int = 0,
    ) -> None:
        # A remote OPeNDAP/THREDDS URL (e.g. "https://.../foo.nc") must reach
        # xarray as a string; see is_remote_url() for why Path() breaks it.
        if is_remote_url(path):
            self.path = path
        else:
            self.path = Path(path)
        self.crop_bounds = crop_bounds
        # Grid-point buffer count (used by topo_entries/dtopo_entries to bake a
        # coordinate margin into crop_bounds).  TopoInspector re-sets this from
        # its own signature; DTopoInspector inherits it here.
        self.buffer = int(buffer)
        # Activate Dask-lazy chunking if dask is available; fall back to
        # netCDF4 native lazy loading so dask is an optional dependency.
        try:
            import dask  # noqa: F401
            chunks: dict | str = {}
        except ImportError:
            chunks = None
        # Choose an explicit engine so files whose extension xarray does not
        # recognise still open.  GeoClaw dtopo/topo files are often named with
        # domain-specific suffixes (e.g. '.dtt3'), and xarray's extension-based
        # engine guessing raises "did not find a match in any of xarray's ...
        # IO backends" for those even though the bytes are valid NetCDF.
        # Prefer netcdf4, fall back to h5netcdf, else leave as None so xarray
        # guesses (and raises its own clear error if no engine is installed).
        # NB: the Python *module* is imported as ``netCDF4`` (mixed case) while
        # xarray registers the *engine* as ``netcdf4`` (lower case), so the
        # existence check and the engine name differ -- probing find_spec with
        # the lower-case engine name silently fails and defeats this logic.
        engine = next(
            (engine_name
             for module_name, engine_name in (("netCDF4", "netcdf4"),
                                              ("h5netcdf", "h5netcdf"))
             if importlib.util.find_spec(module_name) is not None),
            None,
        )
        # mask_and_scale=True (default) so fill values appear as NaN.
        # decode_timedelta=False: a numeric time coordinate with a bare
        # duration-style units attribute (e.g. "seconds", as written by
        # DTopography._write_netcdf) must stay a plain float array here.
        # Some xarray versions otherwise auto-decode it into timedelta64[ns],
        # and naively casting that to float (as a "seconds" value) reads back
        # the raw nanosecond tick count -- a billion-fold error.
        self.ds: xr.Dataset = xr.open_dataset(
            self.path, engine=engine, chunks=chunks, mask_and_scale=True,
            decode_timedelta=False,
        )

    # ------------------------------------------------------------------
    # Coordinate discovery
    # ------------------------------------------------------------------

    def _find_coord_name(
        self,
        axis_letter: str,
        std_names: list[str],
        fallback_names: list[str],
    ) -> Optional[str]:
        """Find a coordinate by CF conventions: axis > standard_name > name."""
        # 1. Check axis attribute (highest CF priority)
        for name, coord in self.ds.coords.items():
            if coord.attrs.get('axis', '').upper() == axis_letter:
                return str(name)
        # 2. Check standard_name
        for name, coord in self.ds.coords.items():
            if coord.attrs.get('standard_name', '') in std_names:
                return str(name)
        # 3. Fallback: common names (case-insensitive)
        coord_lower = {str(n).lower(): str(n) for n in self.ds.coords}
        for fname in fallback_names:
            if fname.lower() in coord_lower:
                return coord_lower[fname.lower()]
        return None

    def _require_coord(
        self,
        axis_letter: str,
        std_names: list[str],
        fallback_names: list[str],
        label: str,
    ) -> str:
        name = self._find_coord_name(axis_letter, std_names, fallback_names)
        if name is None:
            raise ValueError(
                f"Cannot find {label} coordinate in '{self.path}'.  "
                f"Expected axis='{axis_letter}', standard_name in {std_names}, "
                f"or a name in {fallback_names}.  "
                f"Available coordinates: {list(self.ds.coords)}"
            )
        return name

    def _find_x_name(self) -> str:
        return self._require_coord(
            'X',
            ['longitude'],
            ['longitude', 'lon', 'x', 'nav_lon', 'LONGITUDE', 'LON'],
            'longitude',
        )

    def _find_y_name(self) -> str:
        return self._require_coord(
            'Y',
            ['latitude'],
            ['latitude', 'lat', 'y', 'nav_lat', 'LATITUDE', 'LAT'],
            'latitude',
        )

    def _find_time_name(self) -> Optional[str]:
        return self._find_coord_name(
            'T',
            ['time'],
            ['time', 't', 'TIME', 'valid_time'],
        )

    # ------------------------------------------------------------------
    # Convention detection
    # ------------------------------------------------------------------

    def _detect_lon_wrap(self, x_name: str) -> Optional[int]:
        """Longitude wrap convention for a geographic x axis, else None.

        Returns 360 if longitudes span [0, 360], 180 if [-180, 180].

        The axis is assumed geographic unless there is positive evidence it is
        a projected / rectilinear grid (length units such as ``m``/``km``, a
        projection ``standard_name``, or coordinate values outside the
        plausible degree range [-360, 360]).  In that case it returns None and
        the 0–360 wrap machinery is skipped entirely — such an axis never
        wraps.  Defaulting to geographic preserves behavior for the many files
        whose lon/lat coordinates carry no explicit CF units.
        """
        coord = self.ds[x_name]
        units = str(coord.attrs.get('units', '')).strip().lower()
        std_name = coord.attrs.get('standard_name', '')
        x_min = float(coord.min())
        x_max = float(coord.max())
        if not is_geographic_lon(x_min, x_max, units, std_name):
            return None
        return 360 if x_max > 180.0 else 180

    def _detect_y_increasing(self, y_name: str) -> bool:
        """Return True if y increases with array index, else False."""
        y_vals = self.ds[y_name].values
        return bool(y_vals[0] < y_vals[-1])

    def _detect_dim_order(
        self,
        var_name: str,
        x_name: str,
        y_name: str,
        time_name: Optional[str],
    ) -> list[str]:
        """
        Return dimension order for *var_name* using canonical role names
        ('x', 'y', 'time').  Unknown dims are passed through as-is.
        """
        dim_map: dict[str, str] = {x_name: 'x', y_name: 'y'}
        if time_name is not None:
            dim_map[time_name] = 'time'
        return [dim_map.get(d, d) for d in self.ds[var_name].dims]

    # ------------------------------------------------------------------
    # Fill value
    # ------------------------------------------------------------------

    def _resolve_fill_value(self, var_name: str) -> Optional[float]:
        """
        Return fill value with CF-correct precedence: _FillValue > missing_value.

        Note: xarray with mask_and_scale=True has already decoded fill values
        to NaN in the data arrays, but the original attribute is preserved.
        """
        attrs = self.ds[var_name].attrs
        if '_FillValue' in attrs:
            return float(attrs['_FillValue'])
        if 'missing_value' in attrs:
            return float(attrs['missing_value'])
        # xarray may have moved _FillValue to encoding dict
        enc = self.ds[var_name].encoding
        if '_FillValue' in enc:
            return float(enc['_FillValue'])
        return None

    # ------------------------------------------------------------------
    # Crop bounds validation
    # ------------------------------------------------------------------

    def _validate_crop_bounds(
        self,
        x_name: str,
        y_name: str,
        crop_bounds: tuple[float, float, float, float],
    ) -> None:
        """Raise ValueError if crop_bounds exceed file spatial extent."""
        lon_min, lon_max, lat_min, lat_max = crop_bounds
        fx_min = float(self.ds[x_name].min())
        fx_max = float(self.ds[x_name].max())
        fy_min = float(self.ds[y_name].min())
        fy_max = float(self.ds[y_name].max())

        if lon_min < fx_min or lon_max > fx_max:
            raise ValueError(
                f"crop_bounds lon [{lon_min}, {lon_max}] exceed file extent "
                f"[{fx_min}, {fx_max}] in '{self.path}'."
            )
        if lat_min < fy_min or lat_max > fy_max:
            raise ValueError(
                f"crop_bounds lat [{lat_min}, {lat_max}] exceed file extent "
                f"[{fy_min}, {fy_max}] in '{self.path}'."
            )

    # ------------------------------------------------------------------
    # Core inspection
    # ------------------------------------------------------------------

    def inspect(
        self,
        var_name: str,
        time_name_override: Optional[str] = None,
    ) -> FileMetadata:
        """
        Interrogate *var_name* and return a FileMetadata instance.

        Parameters
        ----------
        var_name : str
            Name of the primary data variable (used to determine dim_order).
        time_name_override : str, optional
            Force a specific time coordinate name instead of auto-detecting.
        """
        if var_name not in self.ds:
            raise KeyError(
                f"Variable '{var_name}' not found in '{self.path}'.  "
                f"Available: {list(self.ds.data_vars)}"
            )

        x_name = self._find_x_name()
        y_name = self._find_y_name()
        time_name = (
            time_name_override
            if time_name_override is not None
            else self._find_time_name()
        )

        lon_wrap = self._detect_lon_wrap(x_name)
        y_increasing = self._detect_y_increasing(y_name)
        dim_order = self._detect_dim_order(var_name, x_name, y_name, time_name)
        fill_value = self._resolve_fill_value(var_name)

        if self.crop_bounds is not None:
            self._validate_crop_bounds(x_name, y_name, self.crop_bounds)

        return FileMetadata(
            source_file=self.path,
            x_name=x_name,
            y_name=y_name,
            time_name=time_name,
            lon_wrap=lon_wrap,
            y_increasing=y_increasing,
            dim_order=dim_order,
            fill_value=fill_value,
            crop_bounds=self.crop_bounds,
        )

    def close(self) -> None:
        self.ds.close()

    def __enter__(self) -> 'NetCDFInspector':
        return self

    def __exit__(self, *args: object) -> None:
        self.close()

    # ------------------------------------------------------------------
    # Shared unit resolution (used by Topo and DTopo inspectors)
    # ------------------------------------------------------------------

    def _check_units(self, contract: str) -> str:
        """
        Resolve ``self.var_name``'s units against *contract*.

        Returns the source unit string; the caller (or Fortran, via the
        descriptor ``scale_factor``) converts the data when it is a recognized
        non-contract unit.  Only the topo and dtopo inspectors call this, and
        their contract is a vertical length in meters:

        * missing ``units`` -> ``self.assume_units`` if set (treated as if it
          were declared), else the contract unit with a warning (#782: vertical
          values are effectively always meters, and many real files declare
          nothing; the topo magnitude check still applies);
        * unrecognized / dimensionally-incompatible unit -> ValueError;
        * recognized non-contract unit (e.g. ``km``) -> returned for conversion
          (a warning is emitted); the caller resolves the scale factor.
        """
        var_name = self.var_name
        cf_unit = self.ds[var_name].attrs.get('units', '')
        assume = getattr(self, 'assume_units', None)

        if not cf_unit:
            if assume is None:
                warnings.warn(
                    f"Variable '{var_name}' in '{self.path}' has no 'units' "
                    f"attribute; assuming '{contract}'.  Add a CF 'units' "
                    f"attribute to the file, or pass "
                    f"assume_units='{contract}' to state it and silence this.",
                    UserWarning,
                    stacklevel=3,
                )
                return contract
            cf_unit = assume  # treat the assumed unit as if declared

        if _unit_matches_contract(cf_unit, contract):
            return cf_unit

        canonical = _normalize_cf_unit(cf_unit)
        if canonical is None:
            raise ValueError(
                f"Unrecognized units '{cf_unit}' on variable '{var_name}' "
                f"in '{self.path}'.  Contract requires '{contract}'.  "
                f"Pre-convert the file to '{contract}'."
            )

        warnings.warn(
            f"Variable '{var_name}' in '{self.path}' has units '{cf_unit}'; "
            f"converting to '{contract}' on read.",
            stacklevel=3,
        )
        return cf_unit


# ---------------------------------------------------------------------------
# Topo inspector
# ---------------------------------------------------------------------------

class TopoInspector(NetCDFInspector):
    """
    Interrogate a NetCDF bathymetry/topography file.

    Additional checks beyond the base class:

    * Verifies the data variable's units attribute matches the contract unit
      (meters).  If units are convertible via units.py, records the
      source units in the metadata; Fortran will need a conversion factor.
      If units are unrecognized, raises ValueError.
    * Checks for fill values (NaN) within the crop region and raises
      ValueError — silent NaN in bathymetry is numerically fatal.

    Parameters
    ----------
    path : str or Path
        Path to the NetCDF topography file.
    var_name : str, optional
        Name of the elevation/bathymetry variable (e.g. ``'z'``,
        ``'elevation'``).  If omitted, the variable is auto-detected by
        searching for known CF ``standard_name`` values
        (``surface_altitude``, ``height_above_mean_sea_level``, …) and
        then falling back to common names (``z``, ``elevation``, ``topo``,
        …).  A ``ValueError`` is raised if no match is found.
    crop_bounds : tuple of four floats, optional
        (lon_min, lon_max, lat_min, lat_max).
    assume_units : str, optional
        Unit of a file whose elevation variable has *no* ``units``
        attribute, treated as if declared (``'km'`` converts).  Without it
        such a file is read as meters with a warning; ``'m'`` states that
        and silences the warning.
    skip_sanity_check : bool, optional
        Skip the post-unit-resolution magnitude sanity check (see
        ``_check_magnitude``).  Escape hatch for exotic-but-valid files;
        defaults to False.
    """

    def __init__(
        self,
        path: str | Path,
        var_name: Optional[str] = None,
        crop_bounds: Optional[tuple[float, float, float, float]] = None,
        assume_units: Optional[str] = None,
        skip_sanity_check: bool = False,
    ) -> None:
        super().__init__(path, crop_bounds)
        self.var_name = var_name
        self.assume_units = assume_units
        self.skip_sanity_check = skip_sanity_check

    # ------------------------------------------------------------------
    # Variable auto-detection
    # ------------------------------------------------------------------

    #: CF standard_names that indicate an elevation / bathymetry variable,
    #: ordered from most specific to most generic.
    _TOPO_CF_STANDARD_NAMES: tuple[str, ...] = (
        'surface_altitude',
        'height_above_mean_sea_level',
        'height_above_reference_ellipsoid',
        'bedrock_altitude',
        'altitude',
        'height',
        'sea_floor_depth_below_geoid',
    )

    #: Common variable names for elevation / bathymetry data.
    _TOPO_FALLBACK_NAMES: tuple[str, ...] = (
        'z', 'Z',
        'elevation', 'Elevation', 'ELEVATION',
        'topo', 'TOPO',
        'height', 'HEIGHT',
        'altitude', 'ALTITUDE',
        'depth', 'DEPTH',
        'Band1',
        'dem', 'DEM',
        'topography', 'bathymetry', 'bathy',
        'bedrock',
    )

    def _find_topo_var_name(self) -> str:
        """
        Auto-detect the elevation/bathymetry variable.

        Search order:
        1. CF ``standard_name`` attribute against known elevation standard names.
        2. Variable name against ``_TOPO_FALLBACK_NAMES`` (case-sensitive).

        Returns the matched variable name.  Raises ValueError if nothing is found.
        """
        # 1. CF standard_name lookup across all data variables
        for std_name in self._TOPO_CF_STANDARD_NAMES:
            for var_name, var in self.ds.data_vars.items():
                if var.attrs.get('standard_name', '') == std_name:
                    return str(var_name)

        # 2. Name-based fallback
        available = {str(k) for k in self.ds.data_vars}
        for name in self._TOPO_FALLBACK_NAMES:
            if name in available:
                return name

        raise ValueError(
            f"Cannot auto-detect elevation variable in '{self.path}'.  "
            f"No data variable matched known CF standard_names "
            f"{self._TOPO_CF_STANDARD_NAMES} or fallback names "
            f"{self._TOPO_FALLBACK_NAMES}.  "
            f"Pass var_name explicitly.  "
            f"Available data variables: {sorted(available)}"
        )

    # ------------------------------------------------------------------
    # Unit verification
    # ------------------------------------------------------------------

    def _check_topo_units(self) -> str:
        """
        Resolve the elevation variable's units against the meters contract.

        Returns the source unit string; the caller (or Fortran, via the
        descriptor ``scale_factor``) converts the data to meters when it is a
        recognized non-meter unit:

        * missing ``units`` -> ``assume_units`` if set (treated as if it were
          declared), else meters with a warning;
        * unrecognized / dimensionally-incompatible unit -> ValueError;
        * recognized non-meter unit (e.g. ``km``) -> returned for conversion
          (a warning is emitted).
        """
        return self._check_units(GEOCLAW_NETCDF_UNITS['topo'])

    # ------------------------------------------------------------------
    # Fill value check within crop region
    # ------------------------------------------------------------------

    def _crop_var(self, x_name: str, y_name: str, y_increasing: bool):
        """Return the elevation variable restricted to ``self.crop_bounds``.

        Returns the full variable when no crop bounds are set.  Shared by the
        fill-value and magnitude scans so both look at the same region.
        """
        var = self.ds[self.var_name]
        if self.crop_bounds is not None:
            lon_min, lon_max, lat_min, lat_max = self.crop_bounds
            # For a decreasing y axis the slice must be reversed.
            lat_slice = (
                slice(lat_min, lat_max)
                if y_increasing
                else slice(lat_max, lat_min)
            )
            var = var.sel({
                x_name: slice(lon_min, lon_max),
                y_name: lat_slice,
            })
        return var

    def _check_topo_magnitude(
        self,
        x_name: str,
        y_name: str,
        y_increasing: bool,
        scale_factor: float,
    ) -> None:
        """Raise if resolved elevation extrema are physically implausible.

        Mirrors ``_check_fill_in_crop``: a single bounded Dask reduction over
        the crop region.  Extrema are multiplied by *scale_factor* so the check
        runs on meters (the value Fortran ultimately sees).
        """
        if self.skip_sanity_check:
            return
        var = self._crop_var(x_name, y_name, y_increasing)
        vmin = float(var.min().compute()) * scale_factor
        vmax = float(var.max().compute()) * scale_factor
        _check_magnitude('topo', vmin, vmax,
                         var_name=self.var_name, path=str(self.path))

    def _check_fill_in_crop(
        self,
        x_name: str,
        y_name: str,
        y_increasing: bool,
    ) -> None:
        """
        Check for NaN / fill values within the crop region.

        This triggers a bounded Dask computation (scalar boolean result).
        Raises ValueError if any fill values are present — silent NaN in
        bathymetry would silently corrupt simulation output.
        """
        var = self._crop_var(x_name, y_name, y_increasing)

        # This .compute() is intentional: we must confirm no fill values exist.
        has_fill = bool(var.isnull().any().compute())
        if has_fill:
            region_str = (
                f"crop region {self.crop_bounds}" if self.crop_bounds is not None
                else "full file extent"
            )
            raise ValueError(
                f"Fill values (NaN) found in topography variable '{self.var_name}' "
                f"within {region_str} of '{self.path}'.  "
                f"Silent NaN in bathymetry would corrupt simulation results.  "
                f"Fill holes before using this file."
            )

    # ------------------------------------------------------------------
    # Public interface
    # ------------------------------------------------------------------

    def inspect_topo(self, fill_scan: bool = True) -> TopoMetadata:
        """
        Fully inspect the topo file and return a TopoMetadata instance.

        *fill_scan* controls the two data-reading checks (fill values and
        elevation magnitude).  They are the only part of this method that
        touches the array rather than its metadata, and they cost a pass over
        the current crop region -- or over the **whole file** when
        ``crop_bounds`` is None, which for a remote global DEM means
        downloading it.  Pass False to skip them when the caller only needs
        metadata; everything else is unaffected.
        """
        if self.var_name is None:
            self.var_name = self._find_topo_var_name()
        base = self.inspect(self.var_name)
        # Descriptor/Fortran path converts recognized non-meter units: record
        # the source unit and a multiplicative scale_factor that Fortran
        # applies on read (missing/unrecognized units still raise).
        source_units = self._check_topo_units()
        scale_factor = _units_scale(source_units, GEOCLAW_NETCDF_UNITS['topo'])
        if fill_scan:
            self._check_fill_in_crop(base.x_name, base.y_name,
                                     base.y_increasing)
            self._check_topo_magnitude(base.x_name, base.y_name,
                                       base.y_increasing, scale_factor)

        return TopoMetadata(
            **dataclasses.asdict(base),
            var_name=self.var_name,
            source_units=source_units,
            scale_factor=scale_factor,
            fill_action='abort',  # fill in topo crop region is always fatal
            lon_wrap_offset=0.0,
            units_attr=_units_attr(self.ds[self.var_name]),
        )

    def topo_entries(self, fill_scan: bool = True,
                     coordinate_system: Optional[int] = None) -> list[list]:
        """
        Return a list of ready-to-use topo entries for topofiles.

        Each entry is [4, filepath, TopoMetadata]. When no wrapping is needed
        this returns a list of one entry. When crop_bounds straddle the file's
        lon cut point, returns two entries pointing to the same file with
        different lon_wrap_offset and crop_bounds values.

        crop_bounds on the inspector are in domain coordinates; this method
        converts them to each entry's file coordinates before storing in the
        returned metadata.  That per-entry crop_bounds is for Python only and
        is not written to topo.data.  ``TopographyData.write`` turns it back
        into the entry's ``crop_extent`` when the entry has none, and Fortran
        recovers the window in the file from ``crop_extent`` minus
        ``lon_wrap_offset``.

        *fill_scan* is forwarded to :meth:`inspect_topo`.  Note that the
        inspection below runs with ``crop_bounds`` unset -- it has to, because
        a wrapping crop lies outside the file extent by construction and would
        fail validation -- so with ``fill_scan=True`` those checks scan the
        **entire file** and reject NaN anywhere in it, not just in the crop.
        For a global DEM that is expensive and usually wrong; callers that
        only need the descriptor metadata (``TopographyData.write``) pass
        False.  Scoping the scan to each returned entry's own crop is the
        better answer and is tracked for the topo-input refactor.

        *coordinate_system* is the run's authoritative system (GeoClaw
        ``geodata``: 1 = Cartesian, 2 = lon-lat).  When provided it gates
        antimeridian wrapping via :func:`coordinate_tools.resolve_wrap` and
        raises on a genuine geographic/Cartesian mismatch; ``None`` (the
        default) falls back to the per-file heuristic (no cross-check).
        """

        # Interrogate without crop validation: self.crop_bounds is in domain
        # coordinates, which may lie outside the file extent.
        saved_crop = self.crop_bounds
        self.crop_bounds = None
        try:
            meta = self.inspect_topo(fill_scan=fill_scan)
        finally:
            self.crop_bounds = saved_crop

        # Classify the file's x axis and gate wrapping on the run's coordinate
        # system (authoritative).  This runs even when no crop is requested so a
        # geographic-vs-Cartesian mismatch is caught regardless of cropping.
        lon_coords = self.ds[meta.x_name].values
        file_lon_min = float(lon_coords.min())
        file_lon_max = float(lon_coords.max())
        _xattrs = self.ds[meta.x_name].attrs
        nature = classify_lon_axis(
            _xattrs.get('units'), _xattrs.get('standard_name'),
            file_lon_min, file_lon_max)
        allow_wrap = resolve_wrap(coordinate_system, nature)

        if saved_crop is None:
            return [[4, self.path, dataclasses.replace(meta, lon_wrap_offset=0.0)]]

        assert saved_crop is not None  # narrowing hint: already returned above
        if len(lon_coords) > 1:
            lon_resolution = float(abs(lon_coords[1] - lon_coords[0]))
        else:
            lon_resolution = 1e-10  # single-point file, no gap tolerance needed
        crop_lon_min, crop_lon_max, crop_lat_min, crop_lat_max = saved_crop

        # The +/-360 wrap candidates only make sense for a geographic longitude
        # axis under a geographic run; ``allow_wrap`` was resolved above from the
        # run's coordinate_system (authoritative) and the file's axis nature.
        # For a non-wrapping axis, only the identity offset is tried so the crop
        # is taken straight from the file extent.
        entries_spec = _compute_lon_entries(
            file_lon_min, file_lon_max, crop_lon_min, crop_lon_max,
            max_gap=lon_resolution,
            allow_wrap=allow_wrap,
        )

        result = []
        for file_crop_min, file_crop_max, lon_offset in entries_spec:
            new_meta = dataclasses.replace(
                meta,
                crop_bounds=(file_crop_min, file_crop_max, crop_lat_min, crop_lat_max),
                lon_wrap_offset=lon_offset,
            )
            result.append([4, self.path, new_meta])

        return result


# ---------------------------------------------------------------------------
# Met inspector
# ---------------------------------------------------------------------------

class DTopoInspector(NetCDFInspector):
    """
    Interrogate a NetCDF moving-topography (dtopo) file.

    Required roles: longitude, latitude, time, and the deformation (dZ)
    variable.  Beyond the base class this:

    * Discovers the deformation variable (by common names, else the unique
      3-D data variable).
    * Requires time to be the variable's slowest (first) dimension.
    * Validates that the time axis is uniformly spaced — the Fortran dtopo
      machinery reconstructs times as t0 + k*dt.
    * Converts the time axis to simulation seconds: numeric time values pass
      through unchanged; CF datetime values require an explicit
      *time_reference* and become seconds since that reference.

    Parameters
    ----------
    path : str or Path
        Path to the NetCDF file.
    var_name : str, optional
        Name of the deformation variable; auto-discovered if omitted.
    time_reference : str or datetime-like, optional
        Reference datetime when the file's time axis decodes to datetimes.
    crop_bounds : tuple of four floats, optional
        (lon_min, lon_max, lat_min, lat_max); validated against file extent.
    """

    _VAR_NAME_CANDIDATES = ('dz', 'dZ', 'deformation', 'displacement',
                            'dtopo')

    def __init__(
        self,
        path: str | Path,
        var_name: Optional[str] = None,
        time_reference: Optional[str] = None,
        crop_bounds: Optional[tuple[float, float, float, float]] = None,
        assume_units: Optional[str] = None,
    ) -> None:
        super().__init__(path, crop_bounds)
        self.var_name = var_name
        self.time_reference = time_reference
        # Unit of a deformation variable with no 'units' attribute, treated
        # as if declared; without it, meters is assumed with a warning.
        self.assume_units = assume_units

    def _check_dtopo_units(self) -> str:
        """Resolve the deformation variable's units against the meters
        contract (see NetCDFInspector._check_units).  dtopo deformation is in
        meters, the same contract as topography."""
        return self._check_units(GEOCLAW_NETCDF_UNITS['topo'])

    def _find_dtopo_var_name(self) -> str:
        """Find the deformation variable: common names, else unique 3-D var."""
        names_lower = {str(n).lower(): str(n) for n in self.ds.data_vars}
        for cand in self._VAR_NAME_CANDIDATES:
            if cand.lower() in names_lower:
                return names_lower[cand.lower()]

        matches = [str(n) for n, v in self.ds.data_vars.items()
                   if v.ndim == 3]
        if len(matches) == 1:
            return matches[0]
        raise ValueError(
            f"Cannot identify the deformation variable in '{self.path}'.  "
            f"Expected a variable named one of {self._VAR_NAME_CANDIDATES} "
            f"or a unique 3-D data variable; available: "
            f"{list(self.ds.data_vars)}.  Pass var_name explicitly."
        )

    def _compute_time_axis(self, time_name: str) -> dict:
        """Resolve the time axis: how Fortran converts it, and the times.

        Returns a dict with ``time_units`` (the attribute as found, or None),
        ``time_scale`` (seconds per file unit), ``time_offset`` (seconds, or
        None for the default rule) and ``t0``, ``dt``, ``mt`` in simulation
        seconds.  Validates uniform spacing.  The rule for t = 0 (roadmap
        §2.8):

        1. ``time_reference`` given: t = 0 at that date (datetime axis only).
        2. duration axis ("seconds", "hours", no "since"): values as written.
        3. datetime axis with a ``geoclaw_time_reference`` attribute (set by
           ``DTopography.write``; must equal the date in ``units``): t = 0 at
           the reference date.
        4. any other datetime axis: t = 0 at its first time.
        """
        import pandas as pd

        coord = self.ds[time_name]
        tvals = coord.values
        mt = len(tvals)
        raw_units = (coord.encoding.get('units')
                     or coord.attrs.get('units'))
        time_units = str(raw_units) if raw_units else None
        idx = (time_units or '').lower().find(' since ')
        if idx >= 0:
            unit_part, ref_part = time_units[:idx], time_units[idx + 7:]
        else:
            unit_part, ref_part = time_units or '', ''
        time_offset = None

        if ref_part:
            # Datetime axis: seconds since the file's reference date.
            ref = _parse_cf_date(ref_part, time_units, self.path)
            time_scale = _cf_time_units_to_seconds_factor(unit_part.strip())
            if np.issubdtype(tvals.dtype, np.datetime64):
                from_ref = ((tvals - np.datetime64(ref))
                            / np.timedelta64(1, 's')).astype(float)
            elif (np.issubdtype(tvals.dtype, np.floating)
                  or np.issubdtype(tvals.dtype, np.integer)):
                from_ref = np.asarray(tvals, dtype=float) * time_scale
            else:
                raise ValueError(
                    f"Time axis '{time_name}' in '{self.path}' uses a "
                    f"calendar GeoClaw cannot convert (units "
                    f"{time_units!r}); use the standard calendar.")
            marker = coord.attrs.get('geoclaw_time_reference')
            if marker is not None:
                mark = _parse_cf_date(str(marker), time_units, self.path)
                if mark != ref:
                    raise ValueError(
                        f"Time axis '{time_name}' in '{self.path}': "
                        f"geoclaw_time_reference {marker!r} does not match "
                        f"the date in its units ({time_units!r}).  Rewrite "
                        f"the file with DTopography.write.")
            if self.time_reference is not None:
                tref = _parse_cf_date(str(self.time_reference),
                                      'time_reference', self.path)
                time_offset = float((ref - tref).total_seconds())
                seconds = from_ref + time_offset
            elif marker is not None:
                seconds = from_ref
            else:
                seconds = from_ref - from_ref[0]
        else:
            if self.time_reference is not None:
                raise ValueError(
                    f"time_reference was given for '{self.path}', but its "
                    f"time axis '{time_name}' is a duration (units "
                    f"{time_units!r}), not '<unit> since <date>': there is "
                    f"no date to refer to.  Remove time_reference.")
            if np.issubdtype(tvals.dtype, np.datetime64):
                raise ValueError(
                    f"Time axis '{time_name}' in '{self.path}' decodes to "
                    f"datetimes but has no '<unit> since <date>' units.")
            if time_units:
                time_scale = _cf_time_units_to_seconds_factor(time_units)
            else:
                # A bare numeric dtopo time axis has always meant seconds;
                # the assumption stays but is stated (an "hours" file read
                # as seconds runs 3600x too fast).
                warnings.warn(
                    f"Time axis '{time_name}' in '{self.path}' is numeric "
                    f"with no 'units' attribute; assuming seconds. Add a CF "
                    f"'units' attribute (e.g. 'seconds', 'hours') to the "
                    f"time coordinate -- a file in hours read as seconds "
                    f"runs 3600x too fast.",
                    stacklevel=3,
                )
                time_scale = 1.0
            if np.issubdtype(tvals.dtype, np.timedelta64):
                # A duration axis decoded to timedelta64 despite
                # decode_timedelta=False (older xarray): convert properly
                # rather than casting the raw tick count.
                seconds = (tvals / np.timedelta64(1, 's')).astype(float)
            else:
                seconds = np.asarray(tvals, dtype=float) * time_scale

        out = dict(time_units=time_units, time_scale=float(time_scale),
                   time_offset=time_offset, t0=float(seconds[0]), dt=0.0,
                   mt=mt)
        if mt < 2:
            return out
        steps = np.diff(seconds)
        dt = float(steps[0])
        if dt <= 0.0 or not np.allclose(steps, dt, rtol=1e-6, atol=0.0):
            raise ValueError(
                f"Time axis '{time_name}' in '{self.path}' is not uniformly "
                f"increasing (steps range [{steps.min()}, {steps.max()}] s). "
                f"The GeoClaw dtopo reader requires uniform time spacing; "
                f"resample the file first."
            )
        out['dt'] = dt
        return out

    def inspect_dtopo(self) -> DTopoMetadata:
        """Fully inspect the dtopo file and return a DTopoMetadata.

        Verifies deformation units (meters), records the source unit on
        ``self.source_units``, and stores a ``scale_factor`` in the metadata.
        A recognized non-meter unit yields a scale_factor (applied in memory by
        ``DTopography.read`` or by Fortran via the descriptor); a missing unit
        is read as meters with a warning, and an unrecognized one raises.
        """
        if self.var_name is None:
            self.var_name = self._find_dtopo_var_name()
        self.source_units = self._check_dtopo_units()
        base = self.inspect(self.var_name)

        if base.time_name is None:
            raise ValueError(
                f"No time coordinate found in '{self.path}'.  "
                f"dtopography requires a time axis."
            )
        if base.dim_order and base.dim_order[0] != 'time':
            raise ValueError(
                f"Variable '{self.var_name}' in '{self.path}' has dimension "
                f"order {base.dim_order}; the GeoClaw dtopo reader requires "
                f"time as the slowest (first) dimension."
            )

        times = self._compute_time_axis(base.time_name)

        if base.fill_value is not None:
            warnings.warn(
                f"Deformation variable '{self.var_name}' in '{self.path}' "
                f"declares a fill value ({base.fill_value}); dtopography "
                f"must not contain missing cells.",
                UserWarning,
            )

        return DTopoMetadata(
            **dataclasses.asdict(base),
            var_name=self.var_name,
            t0=times['t0'],
            dt=times['dt'],
            mt=times['mt'],
            scale_factor=_units_scale(self.source_units,
                                      GEOCLAW_NETCDF_UNITS['topo']),
            source_units=self.source_units,
            units_attr=_units_attr(self.ds[self.var_name]),
            time_units=times['time_units'],
            time_scale=times['time_scale'],
            time_offset=times['time_offset'],
        )

    def dtopo_entries(self, coordinate_system: Optional[int] = None) -> list[list]:
        """Ready-to-use dtopo entries -- the direct analogue of
        :meth:`TopoInspector.topo_entries`.

        Each entry is ``[4, filepath, DTopoMetadata]``.  A single entry when no
        wrapping is needed; two entries (same file, different ``lon_wrap_offset``
        and file-coordinate ``crop_bounds``) when the crop straddles the file's
        longitude cut (the antimeridian split).  *coordinate_system* gates the
        wrapping (see :func:`coordinate_tools.resolve_wrap`) and raises on a
        geographic/Cartesian mismatch; ``None`` keeps the legacy per-file
        heuristic with no cross-check.
        """
        saved_crop = self.crop_bounds
        self.crop_bounds = None
        try:
            meta = self.inspect_dtopo()
        finally:
            self.crop_bounds = saved_crop

        # Classify the file's x axis and gate wrapping on the run's coordinate
        # system (runs even with no crop so a mismatch is always caught).
        lon_coords = self.ds[meta.x_name].values
        file_lon_min = float(lon_coords.min())
        file_lon_max = float(lon_coords.max())
        _xattrs = self.ds[meta.x_name].attrs
        nature = classify_lon_axis(
            _xattrs.get('units'), _xattrs.get('standard_name'),
            file_lon_min, file_lon_max)
        allow_wrap = resolve_wrap(coordinate_system, nature)

        if saved_crop is None:
            return [[4, self.path,
                     dataclasses.replace(meta, lon_wrap_offset=0.0)]]

        if len(lon_coords) > 1:
            lon_resolution = float(abs(lon_coords[1] - lon_coords[0]))
        else:
            lon_resolution = 1e-10
        crop_lon_min, crop_lon_max, crop_lat_min, crop_lat_max = saved_crop

        # Bake the requested buffer (a grid-point count) into the crop rectangle
        # as a coordinate margin, mirroring topo_entries -- all buffer handling
        # stays on the Python side.
        max_gap = lon_resolution
        if self.buffer:
            lat_coords = self.ds[meta.y_name].values
            if len(lat_coords) > 1:
                lat_resolution = float(abs(lat_coords[1] - lat_coords[0]))
            else:
                lat_resolution = 0.0
            dlon = self.buffer * lon_resolution
            dlat = self.buffer * lat_resolution
            crop_lon_min -= dlon
            crop_lon_max += dlon
            file_lat_min = float(lat_coords.min())
            file_lat_max = float(lat_coords.max())
            crop_lat_min = max(crop_lat_min - dlat, file_lat_min)
            crop_lat_max = min(crop_lat_max + dlat, file_lat_max)
            max_gap = lon_resolution * (self.buffer + 1)

        entries_spec = _compute_lon_entries(
            file_lon_min, file_lon_max, crop_lon_min, crop_lon_max,
            max_gap=max_gap,
            allow_wrap=allow_wrap,
        )

        result = []
        for file_crop_min, file_crop_max, lon_offset in entries_spec:
            new_meta = dataclasses.replace(
                meta,
                crop_bounds=(file_crop_min, file_crop_max,
                             crop_lat_min, crop_lat_max),
                lon_wrap_offset=lon_offset,
            )
            result.append([4, self.path, new_meta])

        return result


class MetInspector(NetCDFInspector):
    """
    Interrogate a NetCDF meteorological forcing file.

    Additional checks beyond the base class:

    * Verifies that all requested variables share the same spatial grid and
      time axis.
    * Validates and (if needed) converts units to contract units via units.py.
    * Converts CF time to seconds from a user-provided reference offset.
    * Detects ensemble/member dimensions and raises if any are non-singleton.

    Parameters
    ----------
    path : str or Path
        Path to the NetCDF file.
    variable_map : dict, optional
        Maps GeoClaw role strings to variable names in the file, e.g.::

            {'wind_u': 'u10', 'wind_v': 'v10', 'pressure': 'msl'}

        Roles not given (or the whole map, when omitted) are auto-discovered
        by CF ``standard_name`` first, then by common variable names.  An
        explicit entry overrides discovery for that role.
    crop_bounds : tuple of four floats, optional
        (lon_min, lon_max, lat_min, lat_max).
    time_reference : str or datetime-like, optional
        Reference datetime for the time_offset calculation.  The
        ``time_offset`` written to the descriptor will be the number of
        seconds between *time_reference* and the first time in the file.
        Defaults to the Unix epoch (1970-01-01T00:00:00).
    fill_action : str, optional
        'abort' or 'warn'.  Met files may legitimately have fill values at
        the domain edges (Fortran handles edge fill).  Default is 'warn'.
    assume_units : dict or bool, optional
        Explicit escape hatch for a file whose forcing variables have *no*
        ``units`` attribute.  This must be set deliberately; missing units are
        never silently assumed.

        A ``{role: unit}`` mapping (e.g. ``{'pressure': 'mbar'}``) states the
        unit for that role and is treated as if the file had declared it, so it
        converts -- the same meaning ``assume_units`` has on
        :class:`TopoInspector` and :class:`DTopoInspector`, spelled per role
        because Met covers several variables with *different* contract units
        and a single string would be ambiguous.

        ``True`` is the deprecated legacy form: it asserts every variable is
        already in its own contract unit and therefore cannot convert.
    format_units : dict, optional
        ``{geoclaw_role: unit_string}`` giving the units documented by the
        storm *format* (e.g. NWS13/OWI pressure is ``mbar``).  Used only for a
        variable that has *no* ``units`` attribute: the format's documented
        unit is assumed and converted (e.g. mbar -> Pa).  Takes precedence over
        ``assume_units`` for the roles it covers.
    skip_sanity_check : bool, optional
        Skip the post-unit-resolution magnitude sanity check on pressure/wind
        (see ``_check_magnitude``).  Escape hatch for exotic-but-valid files;
        defaults to False.
    """

    # Role discovery, in priority order: CF standard_name, then common
    # variable names (case-insensitive; superset of the historical
    # util.get_netcdf_names fallback lists).
    _MET_STANDARD_NAMES = {
        'wind_u': ['eastward_wind', 'x_wind'],
        'wind_v': ['northward_wind', 'y_wind'],
        'pressure': ['air_pressure_at_mean_sea_level',
                     'air_pressure_at_sea_level',
                     'surface_air_pressure'],
    }
    _MET_FALLBACK_NAMES = {
        'wind_u': ['wind_x', 'wind_u', 'u10', 'u'],
        'wind_v': ['wind_y', 'wind_v', 'v10', 'v'],
        'pressure': ['pressure', 'msl', 'sp'],
    }

    def __init__(
        self,
        path: str | Path,
        variable_map: Optional[dict[str, str]] = None,
        crop_bounds: Optional[tuple[float, float, float, float]] = None,
        time_reference: Optional[str] = None,
        fill_action: str = 'warn',
        assume_units: bool = False,
        format_units: Optional[dict[str, str]] = None,
        skip_sanity_check: bool = False,
    ) -> None:
        super().__init__(path, crop_bounds)
        # {geoclaw_role: var_name_in_file}; missing roles auto-discovered
        # in inspect_met() via _resolve_variable_map()
        self.variable_map = variable_map
        self.time_reference = time_reference
        if fill_action not in ('abort', 'warn'):
            raise ValueError(f"fill_action must be 'abort' or 'warn', got '{fill_action}'")
        self.fill_action = fill_action
        self.assume_units = assume_units
        # {role: unit} documented by the storm format (e.g. NWS13/OWI pressure
        # is 'mbar'); used only when a variable has no 'units' attribute.
        self.format_units = format_units or {}
        # Skip the post-unit-resolution magnitude sanity check (escape hatch
        # for exotic-but-valid files); see _check_magnitude.
        self.skip_sanity_check = skip_sanity_check

    # ------------------------------------------------------------------
    # Variable role discovery
    # ------------------------------------------------------------------

    def _resolve_variable_map(
        self,
        overrides: Optional[dict[str, str]],
    ) -> dict[str, str]:
        """Return a complete {role: var_name} map.

        Explicit *overrides* entries are validated against the file and used
        as-is; the remaining roles are discovered by CF ``standard_name``
        first, then by common variable names.
        """
        overrides = dict(overrides or {})
        available = {str(n) for n in self.ds.data_vars} | \
                    {str(n) for n in self.ds.coords}

        bad = {role: name for role, name in overrides.items()
               if name not in available}
        if bad:
            raise ValueError(
                f"The following names in variable_map were not found in "
                f"'{self.path}':\n"
                + "\n".join(f"  '{role}': '{name}'"
                            for role, name in bad.items())
                + f"\nAvailable variables: {sorted(available)}"
            )

        result = dict(overrides)
        names_lower = {str(n).lower(): str(n) for n in self.ds.data_vars}
        for role in ('wind_u', 'wind_v', 'pressure'):
            if role in result:
                continue
            # 1. CF standard_name
            for name, var in self.ds.data_vars.items():
                if var.attrs.get('standard_name', '') in \
                        self._MET_STANDARD_NAMES[role]:
                    result[role] = str(name)
                    break
            if role in result:
                continue
            # 2. Common names (case-insensitive)
            for cand in self._MET_FALLBACK_NAMES[role]:
                if cand in names_lower:
                    result[role] = names_lower[cand]
                    break
            if role not in result:
                raise ValueError(
                    f"Cannot find a variable for met role '{role}' in "
                    f"'{self.path}'.  Expected standard_name in "
                    f"{self._MET_STANDARD_NAMES[role]} or a name in "
                    f"{self._MET_FALLBACK_NAMES[role]}; available: "
                    f"{list(self.ds.data_vars)}.  Pass variable_map to "
                    f"specify it explicitly."
                )
        return result

    # ------------------------------------------------------------------
    # Variable grid/time consistency
    # ------------------------------------------------------------------

    def _check_variable_consistency(
        self,
        x_name: str,
        y_name: str,
        time_name: str,
    ) -> None:
        """
        Verify all variables share the same spatial grid and time axis.

        Raises ValueError on any mismatch.
        """
        ref_role = next(iter(self.variable_map))
        ref_var_name = self.variable_map[ref_role]
        ref_dims = set(self.ds[ref_var_name].dims)

        for role, var_name in self.variable_map.items():
            if var_name not in self.ds:
                raise KeyError(
                    f"Variable '{var_name}' (role '{role}') not found in "
                    f"'{self.path}'.  Available: {list(self.ds.data_vars)}"
                )
            dims = set(self.ds[var_name].dims)
            if dims != ref_dims:
                raise ValueError(
                    f"Variable '{var_name}' (role '{role}') has dims {dims} "
                    f"but '{ref_var_name}' (role '{ref_role}') has dims {ref_dims}.  "
                    f"All met variables must share the same grid; staggered "
                    f"fields (e.g. Arakawa C or B grids) must be interpolated "
                    f"onto common nodes before the run."
                )
            # Verify that the expected coordinate dims are actually present
            for coord_name, label in [
                (x_name, 'longitude'),
                (y_name, 'latitude'),
                (time_name, 'time'),
            ]:
                if coord_name not in dims:
                    raise ValueError(
                        f"Variable '{var_name}' dims {dims} do not include the "
                        f"{label} coordinate '{coord_name}'."
                    )

    # ------------------------------------------------------------------
    # Grid layout check
    # ------------------------------------------------------------------

    _REGRID_HINT = ("GeoClaw reads gridded met forcing only on a rectilinear "
                    "grid (two 1-D coordinate axes, all fields on the same "
                    "nodes); regrid the data once before the run.")

    def _grid_mapping_name(self, var_name: str) -> Optional[str]:
        """CF grid_mapping_name of the grid mapping *var_name* points to."""
        var = self.ds[var_name]
        ref = var.attrs.get('grid_mapping', var.encoding.get('grid_mapping'))
        if not ref:
            return None
        ref = str(ref).split(':')[0].strip()
        if ref not in self.ds.variables:
            return None
        return self.ds[ref].attrs.get('grid_mapping_name')

    def _check_grid_layout(self, x_name: str, y_name: str) -> None:
        """Raise ValueError unless the met grid is rectilinear.

        Rejects, with a message naming the layout: 2-D (curvilinear)
        coordinates, unstructured / reduced grids (longitude and latitude
        along one shared dimension), and rotated-pole grids.  Then checks the
        axes the Fortran ``set_storm`` will check: at least 2 points,
        longitude strictly increasing (as stored, or after the 0-360 ->
        -180-180 shift the Fortran applies), latitude strictly monotone (a
        descending axis is flipped on read).  Staggered fields are caught by
        ``_check_variable_consistency``; a longitude seam inside the cropped
        domain by the Fortran.  See dev/design/gridded_met_interp_theory.md
        sections 1.5 and 1.6.
        """
        x, y = self.ds[x_name], self.ds[y_name]
        for coord, label in ((x, 'longitude'), (y, 'latitude')):
            if coord.ndim >= 2:
                raise ValueError(
                    f"The {label} coordinate '{coord.name}' in '{self.path}' "
                    f"is {coord.ndim}-D with dims {coord.dims}: a 2-D "
                    f"(curvilinear) grid, e.g. a Lambert conformal or polar "
                    f"stereographic model grid.  {self._REGRID_HINT}")
        if x.ndim == 1 and y.ndim == 1 and x.dims == y.dims:
            raise ValueError(
                f"Longitude '{x_name}' and latitude '{y_name}' in "
                f"'{self.path}' share the dimension '{x.dims[0]}': an "
                f"unstructured or reduced (e.g. reduced Gaussian) grid.  "
                f"{self._REGRID_HINT}")

        rotated_std = {'grid_longitude', 'grid_latitude'}
        if (x.attrs.get('standard_name') in rotated_std
                or y.attrs.get('standard_name') in rotated_std
                or any(self._grid_mapping_name(v) ==
                       'rotated_latitude_longitude'
                       for v in self.variable_map.values()
                       if v in self.ds)):
            raise ValueError(
                f"'{self.path}' is on a rotated-pole grid: its axes are "
                f"rotated longitude/latitude, not true ones.  Rotate the "
                f"coordinates and the wind vectors back to true "
                f"north/east.  {self._REGRID_HINT}")

        if x.dims != (x_name,) or y.dims != (y_name,):
            return          # not dimension coordinates: left to later checks
        lon = np.asarray(x.values, dtype=float)
        lat = np.asarray(y.values, dtype=float)
        for vals, label in ((lon, 'longitude'), (lat, 'latitude')):
            if vals.size < 2:
                raise ValueError(
                    f"The {label} axis in '{self.path}' has {vals.size} "
                    f"point(s); bilinear interpolation needs at least 2.")
        shifted = np.where(lon > 180.0, lon - 360.0, lon)
        if not (np.all(np.diff(lon) > 0) or np.all(np.diff(shifted) > 0)):
            raise ValueError(
                f"The longitude axis '{x_name}' in '{self.path}' must be "
                f"strictly increasing (as stored, or after mapping 0-360 to "
                f"-180-180); reverse it and the matching field dimension, "
                f"and remove repeated values.")
        dlat = np.diff(lat)
        if not (np.all(dlat > 0) or np.all(dlat < 0)):
            raise ValueError(
                f"The latitude axis '{y_name}' in '{self.path}' must be "
                f"strictly monotone (either direction); it has repeated "
                f"values or changes direction.")

    # ------------------------------------------------------------------
    # Ensemble dimension check
    # ------------------------------------------------------------------

    def _check_ensemble_dims(
        self,
        known_dims: set[str],
    ) -> None:
        """
        Raise ValueError if any variable has non-singleton extra dimensions.

        Extra dimensions (beyond lon, lat, time) are assumed to be ensemble /
        member axes, which GeoClaw does not support.
        """
        for role, var_name in self.variable_map.items():
            var = self.ds[var_name]
            extra = [d for d in var.dims if d not in known_dims]
            for dim in extra:
                size = self.ds.sizes[dim]
                if size != 1:
                    raise ValueError(
                        f"Variable '{var_name}' (role '{role}') has non-singleton "
                        f"dimension '{dim}' (size {size}).  Ensemble / member "
                        f"dimensions are not supported by GeoClaw.  "
                        f"Select a single member before inspecting."
                    )

    # ------------------------------------------------------------------
    # Unit verification / conversion
    # ------------------------------------------------------------------

    def _check_met_units(self) -> list[MetVariableInfo]:
        """
        Verify units for each variable match its contract unit.

        Returns a list of MetVariableInfo with source_units and a
        scale_factor populated.  A recognized non-contract unit (e.g. ``hPa``,
        ``mbar``, ``knots``) yields a multiplicative scale_factor that Fortran
        applies on read.  Units are never silently assumed: a missing ``units``
        attribute raises ValueError (unless *assume_units* was set), and an
        unrecognized / dimensionally-incompatible unit also raises.
        """
        result: list[MetVariableInfo] = []
        for role, var_name in self.variable_map.items():
            contract = GEOCLAW_NETCDF_UNITS.get(role)
            if contract is None:
                # Role not in contract (e.g. future extension) — just record
                warnings.warn(
                    f"No contract unit defined for role '{role}'.  "
                    f"Skipping unit check for '{var_name}'.",
                    stacklevel=3,
                )
                source_units = self.ds[var_name].attrs.get('units', 'unknown')
                result.append(MetVariableInfo(
                    var_name=var_name,
                    geoclaw_role=role,
                    source_units=source_units,
                ))
                continue

            cf_unit = self.ds[var_name].attrs.get('units', '')
            if not cf_unit:
                if role in self.format_units:
                    # Fall back to the unit documented by the storm format
                    # (e.g. NWS13/OWI pressure = mbar) and fall through to the
                    # match/convert logic below (mbar -> Pa scale, etc.).
                    cf_unit = self.format_units[role]
                elif isinstance(self.assume_units, dict) \
                        and role in self.assume_units:
                    # Per-role override: states the unit, so it converts like a
                    # declaration would (the str form the other inspectors take,
                    # spelled per role because Met covers several variables with
                    # different contract units).
                    cf_unit = self.assume_units[role]
                elif self.assume_units is True:
                    # Legacy bool: "every variable is already in its own
                    # contract unit".  Retained, but the dict form says which
                    # unit for which role and can therefore also convert.
                    warnings.warn(
                        "assume_units=True is deprecated; pass a mapping such "
                        "as assume_units={'pressure': 'mbar'} instead. The bool "
                        "can only assert that data is already in contract "
                        "units, so it cannot convert, and it says nothing about "
                        "which variable it was meant to cover.",
                        DeprecationWarning, stacklevel=3,
                    )
                    result.append(MetVariableInfo(
                        var_name=var_name,
                        geoclaw_role=role,
                        source_units=contract,
                    ))
                    continue
                else:
                    raise ValueError(
                        f"Variable '{var_name}' (role '{role}') in "
                        f"'{self.path}' has no 'units' attribute.  Units are "
                        f"required and never assumed: add a CF 'units' "
                        f"attribute (e.g. '{contract}') to the file, or pass "
                        f"assume_units=True if you are certain the data are "
                        f"already in '{contract}'."
                    )

            if _unit_matches_contract(cf_unit, contract):
                result.append(MetVariableInfo(
                    var_name=var_name,
                    geoclaw_role=role,
                    source_units=cf_unit,
                ))
                continue

            # Recognized non-contract unit (e.g. 'hPa', 'mbar', 'knots'):
            # compute a scale_factor Fortran applies on read.  An
            # unrecognized unit is rejected (never silently misread).
            canonical = _normalize_cf_unit(cf_unit)
            if canonical is None:
                raise ValueError(
                    f"Unrecognized units '{cf_unit}' on variable '{var_name}' "
                    f"(role '{role}') in '{self.path}'.  Contract requires "
                    f"'{contract}'.  Pre-convert the file to '{contract}'."
                )
            scale = _units_scale(cf_unit, contract)
            warnings.warn(
                f"Variable '{var_name}' (role '{role}') in '{self.path}' has "
                f"units '{cf_unit}'; converting to '{contract}' on read "
                f"(scale_factor={scale}).",
                stacklevel=3,
            )
            result.append(MetVariableInfo(
                var_name=var_name,
                geoclaw_role=role,
                source_units=cf_unit,
                scale_factor=scale,
            ))

        return result

    # ------------------------------------------------------------------
    # CF time -> seconds offset
    # ------------------------------------------------------------------

    def _compute_time_offset(self, time_name: str) -> tuple[float, float]:
        """
        Compute (time_offset, time_scale).

        time_offset = seconds between *time_reference* and the first time
        value in the file (after CF decoding by xarray);
        time_scale = seconds per file time unit (1.0 for "seconds since ...",
        3600.0 for "hours since ...", etc.), applied by Fortran on read.

        This reads only the first element of the time coordinate — a minimal
        data fetch, not a full array load.
        """
        import pandas as pd

        time_coord = self.ds[time_name]
        # Access only the first element (.values[0] fetches one chunk element)
        t0_raw = time_coord.values[0]

        # A bare numeric time axis (e.g. units "hours" with no reference date)
        # is not an absolute time.  Feeding it to pd.Timestamp would silently
        # interpret the raw number as nanoseconds and produce a wildly wrong
        # offset (the same class of bug as the dtopo time-axis reader), so
        # reject it explicitly rather than assuming.  A CF datetime axis
        # ("<unit> since <date>") is decoded by xarray to datetime64 and passes
        # through; cftime objects (non-standard calendars) remain object dtype
        # and are handled by the try/except below.
        _t0_arr = np.asarray(t0_raw)
        if (np.issubdtype(_t0_arr.dtype, np.floating)
                or np.issubdtype(_t0_arr.dtype, np.integer)):
            cf_unit = str(time_coord.attrs.get('units', '')).strip()
            raise ValueError(
                f"Time axis '{time_name}' in '{self.path}' is numeric "
                f"(units {cf_unit!r}); met/storm forcing needs an absolute time "
                f"reference.  Give the time coordinate CF units of the form "
                f"'seconds since <date>' (e.g. 'seconds since 2020-01-01'), not "
                f"a bare duration."
            )

        try:
            t0 = pd.Timestamp(t0_raw)
        except Exception as exc:
            raise ValueError(
                f"Cannot convert first time value '{t0_raw}' in '{self.path}' "
                f"to a pandas Timestamp.  Ensure xarray can decode CF time "
                f"(check 'units' and 'calendar' attributes on '{time_name}')."
            ) from exc

        if self.time_reference is None:
            ref = pd.Timestamp('1970-01-01T00:00:00')  # Unix epoch
        else:
            ref = pd.Timestamp(self.time_reference)

        offset_s = (t0 - ref).total_seconds()

        # Seconds per file time unit.  Fortran reads the raw time values as
        # integers and computes
        #   storm_time = nint((raw - raw[0]) * time_scale) + nint(nc_time_offset)
        # so a "hours since"/"days since" axis (e.g. a raw ERA5 file) is
        # converted to seconds via time_scale; a "seconds since" axis gives
        # 1.0 (unchanged).  xarray moves the original units to .encoding after
        # decoding the datetime axis.  An unrecognized time unit raises.
        time_scale = 1.0
        _raw_units = str(time_coord.encoding.get('units')
                         or time_coord.attrs.get('units', '')).strip()
        if ' since ' in _raw_units.lower():
            _unit_part = _raw_units.lower().split(' since ', 1)[0].strip()
            time_scale = _cf_time_units_to_seconds_factor(_unit_part)

        return float(offset_s), float(time_scale)

    # ------------------------------------------------------------------
    # Magnitude sanity check
    # ------------------------------------------------------------------

    def _check_met_magnitude(
        self,
        variable_infos: list[MetVariableInfo],
        x_name: str,
        y_name: str,
    ) -> None:
        """Sanity-check pressure/wind magnitudes; may adjust a scale_factor.

        For each pressure/wind variable, compute the extrema of a single 2-D
        slice (first index of every non-spatial dim -- bounds I/O to one field;
        magnitudes are time-stable), scale them by the resolved ``scale_factor``
        and run ``_check_magnitude``.  A returned pressure correction (hPa/mbar
        mislabeled as Pa) is folded into that variable's ``scale_factor`` in
        place.  Implausible elevation/wind/pressure raise there.
        """
        if self.skip_sanity_check:
            return
        for info in variable_infos:
            if info.geoclaw_role not in ('pressure', 'wind_u', 'wind_v'):
                continue
            var = self.ds[info.var_name]
            # Reduce to a single 2-D field: first index of every dim that is
            # not a spatial coordinate (time and any ensemble dims).
            isel = {d: 0 for d in var.dims if d not in (x_name, y_name)}
            if isel:
                var = var.isel(isel)
            vmin = float(var.min().compute()) * info.scale_factor
            vmax = float(var.max().compute()) * info.scale_factor
            correction = _check_magnitude(
                info.geoclaw_role, vmin, vmax,
                var_name=info.var_name, path=str(self.path),
            )
            if correction != 1.0:
                info.scale_factor *= correction

    # ------------------------------------------------------------------
    # Public interface
    # ------------------------------------------------------------------

    def inspect_met(self) -> MetMetadata:
        """
        Fully inspect the met file and return a MetMetadata instance.

        Roles missing from variable_map are auto-discovered (CF
        standard_name first, then common variable names).
        """
        self.variable_map = self._resolve_variable_map(self.variable_map)

        # Reject unsupported grid layouts before anything reads the
        # coordinates as 1-D axes.
        self._check_grid_layout(self._find_x_name(), self._find_y_name())

        # Use the first variable for base coordinate detection
        primary_var = next(iter(self.variable_map.values()))
        base = self.inspect(primary_var)

        if base.time_name is None:
            raise ValueError(
                f"No time coordinate found in '{self.path}'.  "
                f"Met forcing requires a time axis."
            )

        known_dims = {base.x_name, base.y_name, base.time_name}
        self._check_variable_consistency(
            base.x_name, base.y_name, base.time_name
        )
        self._check_ensemble_dims(known_dims)
        variable_infos = self._check_met_units()
        self._check_met_magnitude(variable_infos, base.x_name, base.y_name)
        time_offset, time_scale = self._compute_time_offset(base.time_name)

        return MetMetadata(
            **dataclasses.asdict(base),
            variables=variable_infos,
            time_offset=time_offset,
            fill_action=self.fill_action,
            time_scale=time_scale,
        )


# ---------------------------------------------------------------------------
# CF Normalizer
# ---------------------------------------------------------------------------

class CFNormalizer:
    """
    Normalize CF metadata in an xarray Dataset.

    Performs in-memory attribute fixups:

    * Renames coordinate variables to CF standard names where unambiguous.
    * Adds ``standard_name``, ``axis``, and ``units`` attributes to coordinate
      variables if missing.
    * Resolves ``_FillValue`` vs ``missing_value`` conflicts (CF precedence:
      ``_FillValue`` wins; ``missing_value`` is promoted if ``_FillValue``
      absent; conflict triggers a warning).

    Does NOT resample, reproject, or modify data values.

    Parameters
    ----------
    ds : xr.Dataset
        Dataset to normalize.  A copy is made; the original is not modified.

    Examples
    --------
    >>> ds_norm = CFNormalizer(ds).normalize()
    """

    # Alias sets for unambiguous renaming
    _LON_ALIASES: frozenset[str] = frozenset(
        {'lon', 'longitude', 'x', 'nav_lon', 'LONGITUDE', 'LON', 'Longitude'}
    )
    _LAT_ALIASES: frozenset[str] = frozenset(
        {'lat', 'latitude', 'y', 'nav_lat', 'LATITUDE', 'LAT', 'Latitude'}
    )
    _TIME_ALIASES: frozenset[str] = frozenset(
        {'time', 't', 'TIME', 'valid_time', 'Time'}
    )

    def __init__(self, ds: xr.Dataset) -> None:
        self.ds = ds.copy()

    def normalize(self) -> xr.Dataset:
        """Apply all normalizations and return the modified dataset."""
        self._rename_coords()
        self._fix_coord_attrs()
        self._resolve_fill_values()
        return self.ds

    def _rename_coords(self) -> None:
        """Rename coordinate variables to CF standard names."""
        rename_map: dict[str, str] = {}
        for name in list(self.ds.coords):
            sname = str(name)
            if sname in self._LON_ALIASES and sname != 'longitude':
                if 'longitude' not in self.ds.coords:
                    rename_map[sname] = 'longitude'
            elif sname in self._LAT_ALIASES and sname != 'latitude':
                if 'latitude' not in self.ds.coords:
                    rename_map[sname] = 'latitude'
            elif sname in self._TIME_ALIASES and sname != 'time':
                if 'time' not in self.ds.coords:
                    rename_map[sname] = 'time'
        if rename_map:
            self.ds = self.ds.rename(rename_map)

    def _fix_coord_attrs(self) -> None:
        """Add standard_name, axis, and units to recognized coordinates."""
        _COORD_STANDARDS: dict[str, tuple[str, Optional[str], str]] = {
            'longitude': ('longitude', 'degrees_east',  'X'),
            'latitude':  ('latitude',  'degrees_north', 'Y'),
            'time':      ('time',      None,            'T'),
        }
        for coord_name, (std_name, units_val, axis) in _COORD_STANDARDS.items():
            if coord_name not in self.ds.coords:
                continue
            attrs = dict(self.ds[coord_name].attrs)
            attrs.setdefault('standard_name', std_name)
            attrs.setdefault('axis', axis)
            if units_val is not None:
                attrs.setdefault('units', units_val)
            self.ds[coord_name].attrs = attrs

    def _resolve_fill_values(self) -> None:
        """
        Resolve _FillValue / missing_value conflicts for all data variables.

        CF precedence: _FillValue wins.  If only missing_value is present it
        is promoted to _FillValue.  Conflicting values trigger a UserWarning.
        """
        for var_name in list(self.ds.data_vars):
            attrs = dict(self.ds[var_name].attrs)
            fv: Optional[float] = attrs.get('_FillValue')
            mv: Optional[float] = attrs.get('missing_value')

            if fv is not None and mv is not None:
                if fv != mv:
                    warnings.warn(
                        f"Variable '{var_name}' has conflicting "
                        f"_FillValue={fv} and missing_value={mv}.  "
                        f"Using _FillValue (CF precedence); "
                        f"missing_value removed.",
                        UserWarning,
                        stacklevel=2,
                    )
                del attrs['missing_value']
                self.ds[var_name].attrs = attrs

            elif mv is not None:
                # Promote missing_value -> _FillValue
                attrs['_FillValue'] = mv
                del attrs['missing_value']
                self.ds[var_name].attrs = attrs


# ---------------------------------------------------------------------------
# Longitude entry computation
#
# ``_compute_lon_entries`` now lives in ``coordinate_tools`` (imported at the top
# of this module and re-exported here for backward compatibility) so that the
# antimeridian-wrap geometry has a single implementation shared by every input
# product and file format.
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Descriptor writer
# ---------------------------------------------------------------------------

class DescriptorWriter:
    """
    Write NetCDF descriptor metadata for GeoClaw input files.

    For topo and dtopo (type 4) entries the descriptor is a fixed set of
    ``value =: key`` lines written after the entry's settings lines in
    *topo.data* / *dtopo.data*.  Fortran reads them in this order and checks
    each key (``read_netcdf_descriptor`` / ``read_dtopo_netcdf_descriptor``);
    see dev/design/topo_input_roadmap.md §2.8 (PR B).  The entry's
    ``lon_wrap_offset`` is not part of the descriptor: it is an entry line for
    every file type, written by ``data._write_preprocessing_block``.

    Usage — topo::

        meta = TopoInspector(path, var_name='z').inspect_topo()
        with open('topo.data', 'a') as f:
            DescriptorWriter.write_topo_descriptor(f, meta)

    Usage — met (storm file)::

        meta = MetInspector(path, var_map).inspect_met()
        with open('storm.nc', 'w') as f:
            f.write('netcdf\\n')   # format header written by caller
            DescriptorWriter.write_met_descriptor(f, meta)
    """

    @staticmethod
    def write_topo_descriptor(f, meta: 'TopoMetadata') -> None:
        """
        Write the descriptor lines for one topo file.

        The lines are TOPO_DESCRIPTOR_KEYS, in order.  The ``nc_`` prefix
        marks them as netCDF-only and matches Fortran's ``nc_*`` variables.
        ``nc_units`` is the variable's units attribute as found (None if
        absent): Fortran checks it against the file.  An absent fill value
        is written as ``None``.  meta.crop_bounds is not written: the
        crop reaches Fortran once, as the entry's crop_extent line (domain
        coordinates), and Fortran gets this entry's window in the file from
        crop_extent minus lon_wrap_offset and the shift.

        Parameters
        ----------
        f : file-like object
            Open for writing (text mode).
        meta : TopoMetadata
            Output of ``TopoInspector.inspect_topo()``.
        """
        from clawpack.geoclaw.data import _fortran_str, _write_keyed

        def _optional_str(v):
            return 'None' if v is None else _fortran_str(v)
        _write_keyed(f, _fortran_str(meta.var_name), 'nc_var_name')
        _write_keyed(f, _fortran_str(meta.x_name), 'nc_x_name')
        _write_keyed(f, _fortran_str(meta.y_name), 'nc_y_name')
        _write_keyed(f, _optional_str(meta.units_attr), 'nc_units')
        _write_keyed(f, repr(float(meta.scale_factor)), 'nc_scale_factor')
        _write_keyed(f, 'None' if meta.fill_value is None
                     else repr(float(meta.fill_value)), 'nc_fill_value')
        _write_keyed(f, _fortran_str(meta.fill_action), 'nc_fill_action')

    @staticmethod
    def write_dtopo_descriptor(f, meta: 'DTopoMetadata') -> None:
        """
        Write the descriptor lines for one dtopo file.

        The lines are DTOPO_DESCRIPTOR_KEYS, in order.  The time axis stays
        in the file: Fortran reads it and computes
        ``nc_time_offset + nc_time_scale * raw`` (``nc_time_offset`` None:
        the default t = 0 rule, applied from the file).  ``nc_units`` and
        ``nc_time_units`` are the attributes the conversions came from;
        Fortran checks both against the file.  meta.crop_bounds is not
        written, as for topo (Fortran has no dtopo crop yet; see
        mandli/geoclaw#15).

        Parameters
        ----------
        f : file-like object
            Open for writing (text mode).
        meta : DTopoMetadata
            Output of ``DTopoInspector.inspect_dtopo()``.
        """
        from clawpack.geoclaw.data import _fortran_str, _write_keyed

        def _optional_str(v):
            return 'None' if v is None else _fortran_str(v)
        _write_keyed(f, _fortran_str(meta.var_name), 'nc_var_name')
        _write_keyed(f, _fortran_str(meta.x_name), 'nc_x_name')
        _write_keyed(f, _fortran_str(meta.y_name), 'nc_y_name')
        _write_keyed(f, _fortran_str(meta.time_name), 'nc_time_name')
        _write_keyed(f, _optional_str(meta.units_attr), 'nc_units')
        _write_keyed(f, repr(float(meta.scale_factor)), 'nc_scale_factor')
        _write_keyed(f, _optional_str(meta.time_units), 'nc_time_units')
        _write_keyed(f, repr(float(meta.time_scale)), 'nc_time_scale')
        _write_keyed(f, 'None' if meta.time_offset is None
                     else repr(float(meta.time_offset)), 'nc_time_offset')

    @staticmethod
    def write_met_descriptor(f, meta: 'MetMetadata') -> None:
        """
        Write the ``&file_info`` / ``&variable_info`` namelist-style body
        of a GeoClaw NetCDF met/storm descriptor file.

        The caller is responsible for writing the ``netcdf`` format header
        line before calling this method.

        Parameters
        ----------
        f : file-like object
            Open for writing (text mode).
        meta : MetMetadata
            Output of ``MetInspector.inspect_met()``.
        """
        f.write("&file_info\n")
        f.write(f"  x_name         = {meta.x_name}\n")
        f.write(f"  y_name         = {meta.y_name}\n")
        f.write(f"  time_name      = {meta.time_name}\n")
        f.write(f"  dim_order      = {','.join(meta.dim_order)}\n")
        # lon_wrap only applies to a geographic longitude axis.  Omit it for a
        # non-geographic x axis (lon_wrap is None): Fortran defaults to 180
        # (no 0-360 normalization), which is the correct no-wrap behavior.
        if meta.lon_wrap is not None:
            f.write(f"  lon_wrap       = {meta.lon_wrap}\n")
        f.write(f"  y_increasing   = {meta.y_increasing}\n")
        if meta.fill_value is not None:
            f.write(f"  fill_value     = {meta.fill_value!r}\n")
        f.write(f"  fill_action    = {meta.fill_action}\n")
        f.write(f"  time_offset    = {meta.time_offset!r}\n")
        f.write(f"  time_scale     = {meta.time_scale!r}\n")
        # meta.crop_bounds is not written: the met crop is the data file's
        # own crop_extent line, which is what Fortran reads.
        f.write("/\n")
        for var in meta.variables:
            f.write(
                f"&variable_info"
                f"  var_name={var.var_name}"
                f"  geoclaw_role={var.geoclaw_role}"
                f"  scale_factor={var.scale_factor!r}"
                f"  /\n"
            )
