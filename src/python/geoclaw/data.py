#!/usr/bin/env python

"""

Classes representing parameters for GeoClaw runs

:Classes:

 - GeoClawData
 - RefinementData
 - TopographyData
 - FGoutData
 - FGmaxData
 - DTopoData
 - QinitData
 - SurgeData
 - MultilayerData
 - FrictionData
 - BoussData
 - GridData1D
 - BoussData1D

:Constants:

 - Rearth - Radius of earth in meters
 - DEG2RAD factor to convert degrees to radians
 - RAD2DEG factor to convert radians to degrees
 - LAT2METER factor to convert degrees in latitude to meters
"""

import copy
import os
from pathlib import Path
import numpy as np
import warnings

import clawpack.clawutil.data
from clawpack.geoclaw.coordinate_tools import CROP_TOL

# Radius of earth in meters.
# For consistency, should always use this value when needed, e.g.
# in setrun.py or topotools:
Rearth = 6367.5e3  # average of polar and equatorial radii

DEG2RAD = np.pi / 180.0
RAD2DEG = 180.0 / np.pi
LAT2METER = Rearth * DEG2RAD

class GeoClawData(clawpack.clawutil.data.ClawData):
    r"""
    Object containing the basic .

    Note that this data object will write out multiple files.
    """
    def __init__(self):
        super(GeoClawData,self).__init__()

        # GeoClaw physics parameters
        self.add_attribute('gravity',9.8)
        self.add_attribute('rho', 1025.0)  # Density of water kg/m^3
        self.add_attribute('rho_air',1.15) # Density of air kg/m^3
        self.add_attribute('ambient_pressure', 101.3e3) # Nominal atmos pressure
        self.add_attribute('earth_radius',Rearth)
        self.add_attribute('coordinate_system',1)
        self.add_attribute('sphere_source',1)  # New starting in v5.10.0
        self.add_attribute('coriolis_forcing',True)
        self.add_attribute('theta_0',45.0)
        self.add_attribute('friction_forcing',True)
        self.add_attribute('manning_coefficient',[0.025])
        self.add_attribute('manning_break',[])

        # GeoClaw algorithm parameters
        self.add_attribute('dry_tolerance',1e-3)
        self.add_attribute('friction_depth',1.0e6)
        self.add_attribute('sea_level',0.0)
        self.add_attribute('speed_limit',50.)


    def write(self,data_source='setrun.py', out_file='geoclaw.data'):

        self.open_data_file(out_file, data_source)

        self.data_write('gravity',
                               description="(gravitational acceleration m/s^2)")
        self.data_write('rho', description="(Density of water kg/m^3)")
        self.data_write('rho_air',description="(Density of air kg/m^3)")
        self.data_write('ambient_pressure',
                                description="(Nominal atmospheric pressure Pa)")
        self.data_write('earth_radius', description="(Radius of the earth m)")
        self.data_write('coordinate_system',
                        description="(1=meters, 2=lon-lat)")
        self.data_write('sphere_source',
                        description="(0=none, 1=only in mass eqn, 2=all)")
        self.data_write('sea_level')
        self.data_write()

        # Forcing terms
        self.data_write('coriolis_forcing')
        if self.coordinate_system == 1 and self.coriolis_forcing:
            self.data_write('theta_0')
        self.data_write('friction_forcing')
        if self.friction_forcing:
            if type(self.manning_coefficient) in [int,float]:
                self.manning_coefficient = [self.manning_coefficient]
            num_manning = len(self.manning_coefficient)
            if len(self.manning_break) != num_manning - 1:
                raise IOError("***manning_break array has wrong length")
            self.data_write(value=num_manning,alt_name='num_manning')
            self.data_write('manning_coefficient')
            self.data_write('manning_break')
            self.data_write('friction_depth')

        self.data_write()

        self.data_write('dry_tolerance')
        self.data_write('speed_limit')

        self.close_data_file()



class RefinementData(clawpack.clawutil.data.ClawData):

    def __init__(self):

        super(RefinementData,self).__init__()

        # Refinement controls
        self.add_attribute('wave_tolerance',1.0e-1)
        self.add_attribute('speed_tolerance', None)
        self.add_attribute('deep_depth',None)      # deprecated
        self.add_attribute('max_level_deep',None)  # deprecated
        self.add_attribute('variable_dt_refinement_ratios',False)


    def write(self,data_source='setrun.py', out_file='refinement.data'):
        # Refinement controls
        self.open_data_file(out_file, data_source)
        self.data_write('wave_tolerance')

        # check if user set deprecated parameters:
        if self.deep_depth is not None:
            w = '\n  *** WARNING: deep_depth parameter ignored as of v5.8.0'
            warnings.warn(w, UserWarning)
        if self.max_level_deep is not None:
            w = '\n  *** WARNING: max_level_deep parameter ignored as of v5.8.0'
            warnings.warn(w, UserWarning)

        if isinstance(self.speed_tolerance, float):
            self.speed_tolerance = [self.speed_tolerance]
        self.data_write('speed_tolerance')
        self.data_write()
        self.data_write('variable_dt_refinement_ratios',
                        description="(Set dt refinement ratios automatically)")
        self.close_data_file()



def _reject_remote_path(path, kind, fetch_hint):
    """Raise if *path* is a URL rather than a local file.

    GeoClaw's Fortran reader opens a filesystem path, and the ``.data`` writers
    run every path through ``os.path.abspath``, which turns a URL into a bogus
    local path (see ``netcdf_utils.is_remote_url``).  The result used to be a
    FileNotFoundError naming a path the user never typed, which gives no hint
    that the real problem is "remote sources must be fetched first".

    *kind* is the noun for the message ("topography"/"dtopography") and
    *fetch_hint* the recipe to show.
    """
    from clawpack.geoclaw.netcdf_utils import is_remote_url

    if is_remote_url(path):
        raise ValueError(
            f"{kind} path is a URL, which GeoClaw's Fortran reader cannot "
            f"open:\n    {path}\n"
            f"Read it in Python first and write a local file, then reference "
            f"that:\n{fetch_hint}")


def _warn_unsupported_1d_preprocessing(t):
    """Warn if a 1D topo file requests preprocessing that 1D cannot honor.

    The 1D Fortran reader takes only a path, so the preprocessing attributes
    are not written to topo.data for a 1D run.  Setting one is far more likely
    to be a mistake than an intent to have it ignored, so say so rather than
    dropping it silently.  Preprocess with the ``topotools`` routines and write
    the result out instead.
    """
    requested = []
    if getattr(t, 'crop_extent', None) is not None:
        requested.append('crop_extent')
    if int(getattr(t, 'coarsen', 1) or 1) != 1:
        requested.append('coarsen')
    if int(getattr(t, 'buffer', 0) or 0) != 0:
        requested.append('buffer')
    if getattr(t, 'align', None) is not None:
        requested.append('align')
    for name in ('x_shift', 'y_shift', 'z_shift'):
        if float(getattr(t, name, 0.0) or 0.0) != 0.0:
            requested.append(name)
    if getattr(t, 'negate_z', False):
        requested.append('negate_z')
    # Meters is what 1D loads anyway, so only a converting unit is ignored.
    _assumed = getattr(t, 'assume_units', None)
    if _assumed is not None:
        from clawpack.geoclaw import netcdf_utils as _ncutils
        if not _ncutils._unit_matches_contract(_assumed, 'm'):
            requested.append('assume_units')

    if requested:
        warnings.warn(
            "Topography preprocessing (%s) is not supported for 1D runs and "
            "will be ignored: the 1D Fortran reader takes only a file path. "
            "Apply it in Python with clawpack.geoclaw.topotools and write the "
            "preprocessed file out instead." % ", ".join(requested),
            UserWarning, stacklevel=4,
        )


def _file_cell_edges(path, topo_type):
    """Cell-edge extent ``(x1, x2, y1, y2)``, spacing ``(dx, dy)`` and point
    extent ``(x1, x2, y1, y2)`` of a topo file, in file coordinates.

    The edges are the outermost grid points plus half a cell, read from the
    header only (``Topography.read_header``), so an ``llcorner`` ASCII header
    and a cell-centered netCDF file both come out as the cells they describe.
    The point extent is returned as read, not rebuilt from the edges: a crop
    clipped to ``(x1 - dx/2) + dx/2`` can land a round-off inside ``x1`` and
    drop the outermost column.
    """
    from clawpack.geoclaw import topotools

    # Set path after construction: Topography(path=...) reads the whole file,
    # which for a global netCDF dataset can be many GB.
    t = topotools.Topography()
    t.path = path
    t.topo_type = abs(topo_type)
    t.read_header()
    x1, x2, y1, y2 = (float(v) for v in t._extent)
    dx, dy = (abs(float(v)) for v in t._delta)
    return ((x1 - dx / 2, x2 + dx / 2, y1 - dy / 2, y2 + dy / 2), (dx, dy),
            (x1, x2, y1, y2))


def _covered_length(lo, hi, intervals):
    """Length of ``[lo, hi]`` covered by the union of *intervals*."""
    covered = 0.0
    reach = lo
    for a, b in sorted(intervals):
        a, b = max(a, reach), min(b, hi)
        if b > a:
            covered += b - a
            reach = b
    return covered


def _check_crop_covered(crop, path, edges, delta, wrap_lon=False):
    """Raise ValueError unless *edges* cover *crop* (both ``[x1, x2, y1, y2]``).

    The topo crop-coverage rule (#760, dev/design/topo_input_roadmap.md §2.7):
    a ``crop_extent`` the file does not cover is an error for every topo type.
    *edges* are the file's cell edges in the frame *crop* is written in, so a
    crop at the edges of a tile is accepted.  With *wrap_lon* the file's
    longitude cells are also tried shifted by +/-360, which is how a type-4
    crop across the antimeridian is covered (by two descriptor entries).
    """
    x1, x2, y1, y2 = (float(v) for v in crop)
    ex1, ex2, ey1, ey2 = edges
    tol_x, tol_y = CROP_TOL * delta[0], CROP_TOL * delta[1]

    shifts = (0.0, 360.0, -360.0) if wrap_lon else (0.0,)
    x_ok = _covered_length(x1, x2, [(ex1 + s, ex2 + s) for s in shifts]) \
        >= (x2 - x1) - tol_x
    y_ok = ey1 - tol_y <= y1 and y2 <= ey2 + tol_y
    if x_ok and y_ok:
        return

    # The overlap the user can use instead.  Longitude that is covered only
    # through the wrap is reported as requested.
    ox = (x1, x2) if x_ok else (max(x1, ex1), min(x2, ex2))
    oy = (max(y1, ey1), min(y2, ey2))

    def _fmt(*values):
        # Rounded so the numbers can be pasted back into setrun.py without
        # the spacing's round-off (-123.99999999999989).
        return ", ".join(repr(round(v, 10)) for v in values)

    if ox[0] < ox[1] and oy[0] < oy[1]:
        overlap = f"the overlap is [{_fmt(*ox, *oy)}]; set crop_extent to it"
    else:
        overlap = "there is no overlap; remove this file from topofiles"
    raise ValueError(
        f"crop_extent [{_fmt(x1, x2, y1, y2)}] for {path} is not covered by "
        f"the file, whose cells span x = [{_fmt(ex1, ex2)}], "
        f"y = [{_fmt(ey1, ey2)}]: {overlap}.")


# ---------------------------------------------------------------------------
# topo.data / dtopo.data notation (dev/design/topo_input_roadmap.md §2.8 PR B)
#
# Every value line is ``value =: key``, optionally followed by ``# comment``,
# in the column layout clawutil's data_write uses.  Fortran reads the lines in
# a fixed order and checks each key (read_keyed_line in utility_module.f90).
# Unset values are ``None``; strings are quoted Fortran strings; logicals are
# T/F.
# ---------------------------------------------------------------------------

def _fortran_str(value):
    """*value* as a quoted Fortran string; an embedded quote is doubled."""
    return "'" + str(value).replace("'", "''") + "'"


def _fortran_bool(value):
    return 'T' if value else 'F'


def _fortran_floats(values):
    """Space-separated reprs (shortest round trip), or None."""
    if values is None:
        return 'None'
    return ' '.join(repr(float(v)) for v in values)


def _write_keyed(f, value, key, comment=None):
    """Write one ``value =: key  # comment`` line."""
    line = f"{str(value).ljust(20)} =: {key.ljust(20)}"
    if comment:
        line += f" # {comment}"
    f.write(line.rstrip() + "\n")


def _write_preprocessing_block(f, t, lon_wrap_offset=0.0):
    """Write the per-file settings lines for one topo/dtopo entry.

    The lines are, in order: crop_extent, coarsen, buffer, align, x_shift,
    y_shift, z_shift, negate_z, lon_wrap_offset.  Shared by
    TopographyData.write() (topo.data) and DTopoData.write() (dtopo.data);
    Fortran reads the same lines in read_topo_settings and
    read_dtopo_settings.  *t* is a topotools.TopoFile or dtopotools.DTopoFile.

    Float values use repr (shortest round-trip representation) so coordinates
    reach Fortran at full precision; %g would truncate to 6 significant
    digits.  An unset crop_extent or align is written as None: the old
    all-zero sentinel could not tell "no align" from align = [0, 0].

    *lon_wrap_offset* is what Fortran adds to the file's longitudes: nonzero
    only for one side of a netCDF crop split at the antimeridian.
    """
    _write_keyed(f, _fortran_floats(t.crop_extent), 'crop_extent',
                 '[x1 x2 y1 y2], domain coordinates')
    _write_keyed(f, f"{int(t.coarsen):d}", 'coarsen')
    # buffer is a count of grid points; Fortran reads an integer.
    _write_keyed(f, f"{int(t.buffer):d}", 'buffer', 'grid points')
    _write_keyed(f, _fortran_floats(t.align), 'align', '[x y]')
    _write_keyed(f, repr(float(t.x_shift)), 'x_shift')
    _write_keyed(f, repr(float(t.y_shift)), 'y_shift')
    _write_keyed(f, repr(float(t.z_shift)), 'z_shift')
    _write_keyed(f, _fortran_bool(t.negate_z), 'negate_z')
    _write_keyed(f, repr(float(lon_wrap_offset)), 'lon_wrap_offset')


def _read_keyed_lines(path):
    """[(key, value)] for every ``value =: key`` line of a .data file.

    Blank lines and ``#`` lines are skipped; anything else without ``=:``
    is an error (a file from an older GeoClaw).
    """
    out = []
    with open(os.path.abspath(path), 'r') as data_file:
        for lineno, line in enumerate(data_file, 1):
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            if '=:' not in s:
                raise ValueError(
                    f"{path}, line {lineno}: {line.rstrip()!r} is not a "
                    f"'value =: key' line. The file was written by an older "
                    f"GeoClaw; regenerate it with 'make data'.")
            value, tail = s.rsplit('=:', 1)
            out.append((tail.split('#', 1)[0].split()[0], value.strip()))
    return out


class _KeyedReader:
    """Consume (key, value) pairs in order, checking each key."""

    def __init__(self, pairs, path):
        self._pairs = list(pairs)
        self._path = path
        self._k = 0

    def peek(self):
        return self._pairs[self._k][0] if self._k < len(self._pairs) else None

    def take(self, key):
        found = self.peek()
        if found != key:
            raise ValueError(
                f"{self._path}: expected key {key!r}, found {found!r}. "
                f"Regenerate it with 'make data'.")
        value = self._pairs[self._k][1]
        self._k += 1
        return value

    def rest(self):
        pairs = self._pairs[self._k:]
        self._k = len(self._pairs)
        return pairs


def _parse_str(value):
    """A quoted Fortran string back to Python."""
    v = value.strip()
    if len(v) >= 2 and v[0] == v[-1] and v[0] in "'\"":
        v = v[1:-1].replace(v[0] * 2, v[0])
    return v


def _parse_floats(value):
    return None if value.strip() == 'None' else [float(v) for v in
                                                 value.split()]


def _parse_bool(value):
    return value.strip().upper().lstrip('.').startswith('T')


def _read_settings(reader, entry):
    """Read the per-file settings lines onto *entry*; return the
    lon_wrap_offset."""
    entry.crop_extent = _parse_floats(reader.take('crop_extent'))
    entry.coarsen = int(reader.take('coarsen'))
    entry.buffer = int(reader.take('buffer'))
    entry.align = _parse_floats(reader.take('align'))
    entry.x_shift = float(reader.take('x_shift'))
    entry.y_shift = float(reader.take('y_shift'))
    entry.z_shift = float(reader.take('z_shift'))
    entry.negate_z = _parse_bool(reader.take('negate_z'))
    return float(reader.take('lon_wrap_offset'))


class TopographyData(clawpack.clawutil.data.ClawData):

    def __init__(self, num_dim=2):

        super(TopographyData,self).__init__()

        # Spatial dimension of the run.  The 1D and 2D codes share this class
        # but not the Fortran reader: src/1d_classic still expects the older
        # topo.data layout (an override_order line, then just a path), while
        # src/2d/shallow reads the per-file preprocessing block.  write()
        # branches on this.  Defaults to 2 so a TopographyData built directly,
        # or by a clawutil that does not yet pass num_dim, is unchanged.
        self.add_attribute('num_dim', num_dim)

        # Topography data
        self.add_attribute('topo_missing', 99999.0)
        self.add_attribute('test_topography', 0)
        self.add_attribute('override_order', False)
        self.add_attribute('topofiles', [])

        # Run coordinate system (mirrors geodata.coordinate_system: 1 =
        # Cartesian, 2 = lon-lat).  Registered but never data_write-n, so it is
        # NOT emitted to topo.data -- it only gates the Python-side antimeridian-
        # wrap early check at write time (the Fortran read applies the
        # authoritative gate).  None => per-file heuristic, no cross-check.
        self.add_attribute('coordinate_system', None)

        # Jump discontinuity
        self.add_attribute('topo_location',-50e3)
        self.add_attribute('topo_left',-4000.0)
        self.add_attribute('topo_right',-200.0)
        self.add_attribute('topo_angle',0.0)

        # Simple oceanic shelf
        self.add_attribute('x0',350e3)
        self.add_attribute('x1',450e3)
        self.add_attribute('x2',480e3)
        self.add_attribute('basin_depth',-3000.0)
        self.add_attribute('shelf_depth',-100.0)
        self.add_attribute('beach_slope',0.008)


    def _normalize_topofiles(self):
        """Return topofiles as a list of ``topotools.TopoFile`` entries.

        Accepts ``TopoFile`` entries and the ``[topo_type, path]`` list form
        (the v5.14 form, not deprecated), plus the internal
        ``[topo_type, path, TopoMetadata]`` entries that
        ``TopoInspector.topo_entries()`` returns.  The 6-element list form is
        deprecated since v5.8.0.  Lists are converted to new entries; a
        ``TopoFile`` is passed through (and may have its ``topo_type`` filled
        in by write()).
        """
        from clawpack.geoclaw.topotools import TopoFile, Topography

        result = []
        for entry in self.topofiles:
            if isinstance(entry, TopoFile):
                result.append(entry)
                continue

            if isinstance(entry, (list, tuple)):
                # Handle old 6-element format [topo_type,minlev,maxlev,t1,t2,path]
                if len(entry) == 6:
                    warnings.warn(
                        "6-element topofile entries are deprecated since v5.8.0 "
                        "(level/time info is ignored). Use [topo_type, path] "
                        "or topotools.TopoFile(path, topo_type) instead.",
                        DeprecationWarning, stacklevel=3,
                    )
                    entry = [entry[0], entry[-1]]

                # [topo_type, path, TopoMetadata] -- from topo_entries()
                if len(entry) == 3:
                    from clawpack.geoclaw.netcdf_utils import TopoMetadata
                    if isinstance(entry[2], TopoMetadata):
                        topo = TopoFile(str(entry[1]), int(entry[0]))
                        object.__setattr__(topo, '_netcdf_meta', entry[2])
                        result.append(topo)
                        continue

                if len(entry) == 2:
                    result.append(TopoFile(str(entry[1]), int(entry[0])))
                    continue

            if isinstance(entry, Topography):
                raise TypeError(
                    f"topofiles holds a Topography ({entry.path!r}). List the "
                    f"file with its settings as a topotools.TopoFile instead, "
                    f"e.g. TopoFile(path, topo_type, crop_extent=[...]); a "
                    f"Topography holds data, not the settings used to load it.")

            raise TypeError(
                f"Unrecognized topofile entry {entry!r}. Expected a "
                f"topotools.TopoFile or a [topo_type, path] list.")
        return result

    def _compute_priority_order(self, topos):
        """Return *topos* sorted coarsest-first (finest = highest priority last).

        Coarsest resolution (largest dx*dy) is placed at index 0 and written
        first in topo.data; the finest file is written last.  Fortran assigns
        rank 1 (highest priority) to the *last* file listed, so last-written =
        finest = highest priority in overlap resolution.  This matches the
        traditional GeoClaw convention of listing topography files from
        coarsest to finest.

        Stable sort: equal-area files preserve their relative input order, so
        among equal-resolution files the last one listed wins.

        When override_order=True the input list is returned unchanged.  The
        caller is responsible for placing the highest-priority (finest) file
        last.  Files are written in the order provided; the last file has the
        highest priority in GeoClaw.

        The spacing comes from each file's header; the Z array is never
        loaded here.
        """
        if self.override_order:
            return list(topos)

        def _cell_area(topo):
            if topo.path is None:
                return float('inf')
            try:
                dx, dy = topo.read_header().delta
                return float(dx) * float(dy)
            except Exception:
                return float('inf')

        # Descending cell area => coarsest first, finest last.  reverse=True
        # keeps the sort stable for equal-area files (they retain input order).
        return sorted(topos, key=_cell_area, reverse=True)

    def _resolve_topo_records(self, topos, out_file):
        """Expand *topos* into the entries that will be written to topo.data.

        Returns a list of ``(fname, topo_type, topo, meta)``.  ``meta`` is a
        ``TopoMetadata`` for type-4 files (written as a CF descriptor block)
        and None otherwise.

        Most files produce exactly one record.  A ``topo_type=4`` file whose
        ``crop_extent`` runs past the file's longitude extent produces one
        record per side of the antimeridian, each with its own
        ``lon_wrap_offset`` -- this is what makes a cross-seam crop work from
        an ordinary ``topofiles.append(topo)`` instead of requiring the caller
        to build descriptors by hand.
        """
        import dataclasses
        from clawpack.geoclaw import netcdf_utils as _ncutils
        from clawpack.geoclaw import topotools

        records = []
        for topo in topos:
            if topo.path is None:
                raise ValueError(
                    f"{topo!r} in topofiles has no path; set TopoFile.path.")
            _reject_remote_path(
                topo.path, "Topography",
                "    topo = topotools.fetch_remote_topo(\n"
                "        url, crop_extent=[...], coarsen=..., buffer=...)\n"
                "    topo.write('topo_cropped.tt3', topo_type=3)\n"
                "    rundata.topo_data.topofiles.append([3, 'topo_cropped.tt3'])\n"
                "Only the requested hyperslab is read, so this does not "
                "download the whole file.")

            # Resolve path relative to out_file's directory, same as before
            fname = os.path.abspath(
                os.path.join(os.path.dirname(out_file), topo.path))

            # topo_type may still be None on a TopoFile built without one;
            # the :3d format would raise a TypeError naming neither the file
            # nor the setting.
            topo_type = topo.topo_type
            if topo_type is None:
                topo_type = topotools.determine_topo_type(topo.path,
                                                          default=None)
                if topo_type is None:
                    raise ValueError(
                        f"topo_type is not set for {topo.path} and cannot be "
                        f"inferred from its extension. Set topo_type on its "
                        f"TopoFile.")
                topo.topo_type = topo_type
            topo._check_assume_units_type(topo_type)

            # Type 5 (GeoTIFF) is readable in Python but has no case(5) in the
            # Fortran reader, which aborts with "Unrecognized topo_type".
            if abs(topo_type) == 5:
                warnings.warn(
                    f"{topo.path} is written to {out_file} as topo_type=5 "
                    f"(GeoTIFF). GeoClaw's Fortran reader does not support "
                    f"type 5 and will abort; convert to topo_type 3 or 4 "
                    f"(Topography.write) before running.",
                    UserWarning, stacklevel=3)

            # A descending crop_extent ([170, -170]) never gets here:
            # TopoFile refuses it when it is set, pointing to the continuous
            # spelling ([-190, -170]) that is split across the seam below.

            if abs(topo_type) != 4:
                # ASCII crops are in domain coordinates (after x/y_shift) and
                # never wrap: Fortran clamps the crop to the file, so a crop
                # past the file used to lose the rest silently.
                if topo.crop_extent is not None and abs(topo_type) in (2, 3):
                    edges, delta, _ = _file_cell_edges(fname, topo_type)
                    xs, ys = topo.x_shift, topo.y_shift
                    _check_crop_covered(
                        topo.crop_extent, topo.path,
                        (edges[0] + xs, edges[1] + xs,
                         edges[2] + ys, edges[3] + ys), delta)
                records.append((fname, topo_type, topo, None))
                continue

            # --- type 4: build the CF descriptor block -------------------
            if topo._netcdf_meta is not None:
                # Pre-computed by topo_entries(); already carries the right
                # lon_wrap_offset.  topo.data has no crop_bounds line, so an
                # entry whose crop exists only as the metadata's file-
                # coordinate crop_bounds gets it as crop_extent instead, in
                # domain coordinates.  Fortran subtracts lon_wrap_offset and
                # the shift again and clips to the file, so the window is the
                # same.  A copy, so the caller's object is left alone.
                meta = topo._netcdf_meta
                if topo.crop_extent is None and meta.crop_bounds is not None:
                    xs, ys = topo.x_shift, topo.y_shift
                    x0, x1, y0, y1 = (float(v) for v in meta.crop_bounds)
                    off = float(meta.lon_wrap_offset)
                    topo = copy.copy(topo)
                    topo.crop_extent = [x0 + off + xs, x1 + off + xs,
                                        y0 + ys, y1 + ys]
                records.append((fname, topo_type, topo, meta))
                continue

            # crop_extent is in domain coordinates (after x/y_shift), as for
            # ASCII.  Everything below compares it with the file, so take the
            # shift off first: ``crop`` is the requested crop in the file's
            # own coordinates.  It is used only for these checks and for the
            # inspector; topo.data carries crop_extent itself, and Fortran
            # subtracts the shift (and each entry's lon_wrap_offset) the same
            # way.
            xs, ys = topo.x_shift, topo.y_shift
            crop = ((float(topo.crop_extent[0]) - xs,
                     float(topo.crop_extent[1]) - xs,
                     float(topo.crop_extent[2]) - ys,
                     float(topo.crop_extent[3]) - ys)
                    if topo.crop_extent is not None else None)

            # Opened without crop_bounds so the longitude extent can be read
            # before deciding whether the crop needs wrapping; setting them at
            # construction would validate (and reject) a cross-seam crop first.
            # assume_units reaches both paths below through the inspector:
            # _check_topo_units() here and inspect_topo() in topo_entries().
            with _ncutils.TopoInspector(
                    fname, assume_units=topo.assume_units) as insp:
                if insp.var_name is None:
                    insp.var_name = insp._find_topo_var_name()

                needs_wrap = False
                if crop is not None:
                    # One coverage rule for every topo type (#760): the crop
                    # must lie within the file's cells, or -- for a geographic
                    # file under a geographic run -- within them once shifted
                    # by +/-360, which the two-entry split below handles.
                    edges, delta, points = _file_cell_edges(fname, topo_type)
                    _xc = insp.ds[insp._find_x_name()]
                    wrap_lon = _ncutils.resolve_wrap(
                        self.coordinate_system,
                        _ncutils.classify_lon_axis(
                            _xc.attrs.get('units'),
                            _xc.attrs.get('standard_name'),
                            float(_xc.min()), float(_xc.max())))
                    # Checked in domain coordinates, as for ASCII, so the
                    # message quotes the crop as the user wrote it.
                    _check_crop_covered(
                        topo.crop_extent, topo.path,
                        (edges[0] + xs, edges[1] + xs,
                         edges[2] + ys, edges[3] + ys), delta,
                        wrap_lon=wrap_lon)

                    # Past the cell edges in longitude means the wrap.  Within
                    # half a cell of the outermost points it does not: clip to
                    # the points there, which selects the same points and is
                    # what the inspector's point-based validation expects.
                    # Latitude never wraps.
                    dx, dy = delta
                    needs_wrap = (crop[0] < edges[0] - CROP_TOL * dx
                                  or crop[1] > edges[1] + CROP_TOL * dx)
                    x1, x2 = crop[0], crop[1]
                    if not needs_wrap:
                        x1 = max(x1, points[0])
                        x2 = min(x2, points[1])
                    crop = (x1, x2, max(crop[2], points[2]),
                            min(crop[3], points[3]))

                if not needs_wrap:
                    # Unchanged path: validates crop_bounds (including
                    # latitude) and skips the expensive fill scan, exactly as
                    # before.
                    insp.crop_bounds = crop
                    file_meta = insp.inspect(insp.var_name)
                    # Gate on the run's coordinate system.  This path never
                    # wraps (lon_wrap_offset stays 0.0), but a geographic file
                    # under a Cartesian run -- or the reverse -- is a setup
                    # error worth catching here rather than in Fortran.
                    _xc = insp.ds[file_meta.x_name]
                    _ncutils.resolve_wrap(
                        self.coordinate_system,
                        _ncutils.classify_lon_axis(
                            _xc.attrs.get('units'),
                            _xc.attrs.get('standard_name'),
                            float(_xc.min()), float(_xc.max())))
                    src_units = insp._check_topo_units()
                    scale = _ncutils._units_scale(
                        src_units, _ncutils.GEOCLAW_NETCDF_UNITS['topo'])
                    records.append((fname, topo_type, topo,
                                    _ncutils.TopoMetadata(
                                        **dataclasses.asdict(file_meta),
                                        var_name=insp.var_name,
                                        source_units=src_units,
                                        scale_factor=scale,
                                        fill_action='abort',
                                        lon_wrap_offset=0.0,
                                        units_attr=_ncutils._units_attr(
                                            insp.ds[insp.var_name]))))
                    continue

                # Cross-seam (or wholly off-seam) crop: one entry per side,
                # each with its own lon_wrap_offset.  fill_scan=False because
                # topo_entries inspects with crop_bounds unset, which would
                # otherwise scan the whole file -- ruinous for a global DEM
                # and prone to rejecting NaN far outside the crop.
                insp.crop_bounds = crop
                entries = insp.topo_entries(
                    fill_scan=False,
                    coordinate_system=self.coordinate_system)

            for _entry_type, _entry_path, entry_meta in entries:
                records.append((fname, topo_type, topo, entry_meta))

        return records

    def write(self, data_source='setrun.py', out_file='topo.data'):

        self.open_data_file(out_file, data_source)
        self.data_write(name='topo_missing',
                        description='replace no_data_value in topofile')
        self.data_write(name='test_topography',
                        description='(Type topography specification)')
        if self.test_topography == 0:
            topos = self._normalize_topofiles()
            topos = self._compute_priority_order(topos)

            # Warn if the topo files carry mismatched vertical datums: GeoClaw
            # applies no vertical-datum transformation, so mixing references is
            # a likely error.  Only datums that are actually available (set by
            # the user or read from NetCDF) are compared; None is ignored.
            datums = sorted({str(topo.datum) for topo in topos
                             if getattr(topo, 'datum', None) is not None})
            if len(datums) > 1:
                warnings.warn(
                    "Topography files have mismatched vertical datums (%s). "
                    "GeoClaw does not transform between datums; verify the "
                    "files share a common vertical reference."
                    % ", ".join(datums),
                    UserWarning, stacklevel=2,
                )

            # Resolve first, write second.  A type-4 crop that runs off the
            # file's longitude extent is covered by *two* descriptor entries
            # (one per side of the seam), so the entry count is not known until
            # every file has been resolved -- and ntopofiles is written before
            # the blocks.
            records = self._resolve_topo_records(topos, out_file)

            self.data_write(value=len(records), alt_name='ntopofiles')

            # The 1D Fortran reader (src/1d_classic/shallow/topo_module.f90)
            # was never updated for the per-file preprocessing block: it reads
            # topo_missing, test_topography, ntopofiles, override_order and
            # then a bare path, and none of the preprocessing attributes are
            # implemented for 1D anyway.  Emit the layout it expects rather
            # than a block it would misparse -- without this it reads the path
            # where it wants the override_order logical and dies with
            # "Bad logical value while reading item 1".
            if self.num_dim == 1:
                self.data_write(name='override_order',
                                description='(Override order topo files are used)')

            f = self._out_file
            for fname, topo_type, topo, meta in records:
                f.write("\n")
                _write_keyed(f, _fortran_str(fname), 'topo_path')
                _write_keyed(f, f"{topo_type:d}", 'topo_type')

                if self.num_dim == 1:
                    # No preprocessing block and no NetCDF descriptor: 1D reads
                    # neither.  Warn rather than silently dropping a request.
                    _warn_unsupported_1d_preprocessing(topo)
                    continue

                # The originating TopoFile is reused for every entry it
                # expanded into, so buffer/coarsen/align/shifts reach Fortran
                # for each one.  crop_extent is written as the user gave it,
                # in domain coordinates; for a wrapped pair only the entries'
                # lon_wrap_offset differ, and Fortran derives each entry's
                # window in the file from crop_extent, the offset and the
                # shift.
                _write_preprocessing_block(
                    f, topo, 0.0 if meta is None else meta.lon_wrap_offset)
                if meta is not None:
                    from clawpack.geoclaw import netcdf_utils as _ncutils
                    _ncutils.DescriptorWriter.write_topo_descriptor(f, meta)

        elif self.test_topography == 1:
            self.data_write(name='topo_location',description='(Bathymetry jump location)')
            self.data_write(name='topo_left',description='(Depth to left of bathy_location)')
            self.data_write(name='topo_right',description='(Depth to right of bathy_location)')
        elif self.test_topography == 2 or self.test_topography == 3:
            self.data_write(name='x0',description='(Location of basin end)')
            self.data_write(name='x1',description='(Location of shelf slope end)')
            self.data_write(name='x2',description='(Location of beach slope)')
            self.data_write(name='basin_depth',description='(Depth of basin)')
            self.data_write(name='shelf_depth',description='(Depth of shelf)')
            self.data_write(name='beach_slope',description='(Slope of beach)')
        else:
            raise NotImplementedError("Test topography type %s has not been"
                                        " implemented." % self.test_topography)

        self.close_data_file()


    def read(self, path='topo.data', force=False):
        r"""Read a topo.data file written by write().

        Sets *topo_missing* and *test_topography*, and fills *topofiles* with
        ``topotools.TopoFile`` entries (or reads the test-topography
        parameters).  The entries are the ones written, in the order written
        (finest last unless *override_order*).  Adjacent entries that differ
        only in their lon_wrap_offset are the two sides of one crop split at
        the antimeridian and are read back as the one entry they came from.
        Each key is checked, so a file from an older GeoClaw raises.
        """
        from clawpack.geoclaw.topotools import TopoFile

        reader = _KeyedReader(_read_keyed_lines(path), path)
        self.topo_missing = float(reader.take('topo_missing'))
        self.test_topography = int(reader.take('test_topography'))
        self.topofiles = []
        if self.test_topography != 0:
            for key, value in reader.rest():
                setattr(self, key, float(value))
            return

        ntopofiles = int(reader.take('ntopofiles'))
        if reader.peek() == 'override_order':
            self.override_order = _parse_bool(reader.take('override_order'))
        previous = None
        for _ in range(ntopofiles):
            entry = TopoFile(_parse_str(reader.take('topo_path')),
                             int(reader.take('topo_type')))
            offset = 0.0
            if reader.peek() == 'crop_extent':        # 2D: settings lines
                offset = _read_settings(reader, entry)
            if abs(entry.topo_type) == 4 and reader.peek() == 'nc_var_name':
                from clawpack.geoclaw import netcdf_utils as _ncutils
                for key in _ncutils.TOPO_DESCRIPTOR_KEYS:
                    reader.take(key)
            if (previous is not None and entry == previous[0]
                    and offset != previous[1]):
                continue                       # other side of one split
            self.topofiles.append(entry)
            previous = (entry, offset)
        if reader.peek() is not None:
            raise ValueError(f"{path}: unexpected line for {reader.peek()!r} "
                             f"after the last topo file.")


class FixedGridData(clawpack.clawutil.data.ClawData):

    """
    Deprecated, starting in 5.9.0 use FGoutData instead.
    """

    def __init__(self):

        super(FixedGridData,self).__init__()

        # Fixed Grids
        self.add_attribute('fixedgrids',[])


    def write(self,data_source='setrun.py', out_file='fixed_grids.data'):
        # Fixed grid settings
        msg = 'rundata.fixed_grid_data is deprecated starting in v5.9.0,' \
            + ' use rundata.fgout_data instead'
        #warnings.warn(msg)
        if len(self.fixedgrids) > 0:
            raise AttributeError(msg)


class FGoutData(clawpack.clawutil.data.ClawData):

    def __init__(self):

        super(FGoutData,self).__init__()

        # File name for fgout points and parameters:
        self.add_attribute('fgout_grids',[])


    def write(self,data_source='setrun.py', out_file='fgout_grids.data'):
        self.open_data_file(out_file, data_source)
        num_fgout_grids = len(self.fgout_grids)
        self.data_write(value=num_fgout_grids,alt_name='num_fgout_grids')
        self.data_write()

        fgno_unset = 0  # to use if fg.fgno not set by user
        fgno_list = []  # to check for uniqueness of fgno's

        for fg in self.fgout_grids:
            # if path is relative in setrun, assume it's relative to the
            # same directory that out_file comes from

            if fg.fgno is None:
                # not set by user in setrun
                fgno_unset += 1
                fg.fgno = fgno_unset

            if fg.fgno in fgno_list:
                msg = 'Trying to set fgout grid number to fgno = %i' % fg.fgno \
                      + '\n             but this fgno was already used' \
                      + '\n             Set unique fgno for each fgout grid'
                raise ValueError(msg)

            fgno_list.append(fg.fgno)
            fg.write_to_fgout_data(self._out_file)
        self.close_data_file()

class FGmaxData(clawpack.clawutil.data.ClawData):

    def __init__(self):

        super(FGmaxData,self).__init__()

        # File name for fgmax points and parameters:
        self.add_attribute('fgmax_files',[])
        self.add_attribute('num_fgmax_val',1)
        self.add_attribute('fgmax_grids',[])


    def write(self,data_source='setrun.py', out_file='fgmax_grids.data'):
        if len(self.fgmax_files) > 0:
            msg = '*** fgmax_files has been deprecated, ' \
                  + 'use fgmax_grids instead.'
            raise ValueError(msg)

        # new style:
        self.open_data_file(out_file, data_source)
        num_fgmax_val = self.num_fgmax_val
        if num_fgmax_val not in [1,2,5]:
            raise NotImplementedError(
                   "Expecting num_fgmax_val in [1,2,5], got %s" % num_fgmax_val)
        self.data_write(value=num_fgmax_val, alt_name='num_fgmax_val')
        num_fgmax_grids = len(self.fgmax_grids)
        self.data_write(value=num_fgmax_grids, alt_name='num_fgmax_grids')
        self.data_write()

        fgno_unset = 0  # to use if fg.fgno not set by user
        fgno_list = []  # to check for uniqueness of fgno's

        for fg in self.fgmax_grids:
            # if path is relative in setrun, assume it's relative to the
            # same directory that out_file comes from
            if fg.xy_fname is not None:
                fg.xy_fname = os.path.abspath(os.path.join(\
                              os.path.dirname(out_file),fg.xy_fname))

            if fg.fgno is None:
                # not set by user in setrun
                fgno_unset += 1
                fg.fgno = fgno_unset

            if fg.fgno in fgno_list:
                msg = 'Trying to set fgmax grid number to fgno = %i' % fg.fgno \
                      + '\n             but this fgno was already used' \
                      + '\n             Set unique fgno for each fgmax grid'
                raise ValueError(msg)

            fgno_list.append(fg.fgno)
            fg.write_to_fgmax_data(self._out_file)
        self.close_data_file()


    def read(self, path="fgmax_grids.data", force=False):
        r"""Read a FGMax data file."""

        super(FGmaxData, self).read(path, force=force)

        # Look for basic parameters
        fig_numbers = []
        with open(os.path.abspath(path), 'r') as data_file:
            # Forward to first parameter
            for line in data_file:
                # Regular parameter setting
                if "=:" in line:
                    value, tail = line.split("=:")
                    varname = tail.split()[0]

                    if varname == "num_fgmax_val":
                        self.num_fgmax_val = int(value)
                    elif varname == "num_fgmax_grids":
                        num_fgmax_grids = int(value)

                # Contains a fixed grid number
                elif "# fgno" in line:
                    value, tail = line.split("#")
                    fig_numbers.append(int(value))

        if len(fig_numbers) != num_fgmax_grids:
            raise ValueError("Number of FGMaxGrid numbers found does not ",
                             "equal the number of grids recorded.")

        # Read each fgmax grid
        import clawpack.geoclaw.fgmax_tools
        for (i, grid_num) in enumerate(fig_numbers):
            new_fgmax_grid = clawpack.geoclaw.fgmax_tools.FGmaxGrid()
            new_fgmax_grid.read_fgmax_grids_data(grid_num, data_file=path)
            self.fgmax_grids.append(new_fgmax_grid)



class DTopoData(clawpack.clawutil.data.ClawData):

    def __init__(self, num_dim=2):

        super(DTopoData,self).__init__()

        # See TopographyData.__init__: the 1D Fortran reader expects the older
        # dtopo.data layout, so write() branches on this.
        self.add_attribute('num_dim', num_dim)

        # Moving topograhpy
        self.add_attribute('dtopofiles',[])
        self.add_attribute('dt_max_dtopo', 1.e99)

    def _normalize_dtopofiles(self):
        """Return dtopofiles as a list of ``dtopotools.DTopoFile`` entries.

        Accepts ``DTopoFile`` entries and the ``[dtopo_type, path]`` list form
        (the v5.14 form, not deprecated).  The 4-element list form has warned
        since v5.8.0.
        """
        from clawpack.geoclaw.dtopotools import DTopoFile, DTopography

        result = []
        for entry in self.dtopofiles:
            if isinstance(entry, DTopoFile):
                result.append(entry)
                continue

            if isinstance(entry, (list, tuple)):
                if len(entry) == 4:
                    w = '\n  *** WARNING: dtopofile specs changed in ' + \
                        'v5.8.0 -- Flag level info now ignored'
                    warnings.warn(w, UserWarning)
                    entry = [entry[0], entry[-1]]  # drop minlevel,maxlevel
                if len(entry) == 2:
                    result.append(DTopoFile(str(entry[1]), int(entry[0])))
                    continue
                raise ValueError('Unexpected len(tfile) = %i' % len(entry))

            if isinstance(entry, DTopography):
                raise TypeError(
                    f"dtopofiles holds a DTopography ({entry.path!r}). List "
                    f"the file with its settings as a dtopotools.DTopoFile "
                    f"instead, e.g. DTopoFile(path, dtopo_type, x_shift=...); "
                    f"a DTopography holds data, not the settings used to "
                    f"load it.")

            raise TypeError(
                f"Unrecognized dtopofile entry {entry!r}. Expected a "
                f"dtopotools.DTopoFile or a [dtopo_type, path] list.")
        return result

    def write(self, data_source='setrun.py', out_file='dtopo.data'):

        # Moving topography settings
        self.open_data_file(out_file, data_source)
        dtopos = self._normalize_dtopofiles()
        # Vertical datum per file: declared on the entry, else read from a
        # netCDF file below.  Kept here so the entries are not modified.
        datums_found = [d.datum for d in dtopos]
        self.data_write(value=len(dtopos), alt_name='mdtopofiles')
        self.data_write()
        for k, d in enumerate(dtopos):
            if d.path is None:
                raise ValueError(
                    f"{d!r} in dtopofiles has no path; set DTopoFile.path.")
            # DTopoFile has the same settings as TopoFile, and Python applies
            # all of them, but the Fortran reader does not crop or coarsen
            # dtopo yet (mandli/geoclaw#15; read_dtopo_settings stops).  Fail
            # here, at make data, rather than in the run.
            unsupported = [name for name, is_set in (
                ("crop_extent", d.crop_extent is not None),
                ("coarsen", d.coarsen != 1),
                ("buffer", d.buffer != 0),
                ("align", d.align is not None),
            ) if is_set]
            if unsupported:
                raise NotImplementedError(
                    "%s set for dtopo file %s, but GeoClaw's Fortran reader "
                    "does not crop or coarsen dtopo yet "
                    "(mandli/geoclaw#15). Only x_shift, y_shift, z_shift and "
                    "negate_z reach a run; to crop now, read it with "
                    "DTopoFile.read() and write the result to a new file."
                    % (", ".join(unsupported), d.path))

            _reject_remote_path(
                d.path, "DTopography",
                "    dtopo = dtopotools.DTopography()\n"
                "    dtopo.read(url, dtopo_type=4)\n"
                "    dtopo.write('dtopo_local.tt3', dtopo_type=3)\n"
                "    rundata.dtopo_data.dtopofiles.append([3, 'dtopo_local.tt3'])")

            # if path is relative in setrun, assume it's relative to the
            # same directory that out_file comes from
            fname = os.path.abspath(
                os.path.join(os.path.dirname(out_file), d.path))

            if self.num_dim == 1:
                # 1D reads the path, the type and dt_max_dtopo with one
                # list-directed read each, which ignores the `=: key` rest of
                # the line.  Omit the settings lines: 1D implements none of
                # them, and dt_max_dtopo must be the next value it reads.
                self._out_file.write("\n")
                _write_keyed(self._out_file, _fortran_str(fname), 'dtopo_path')
                _write_keyed(self._out_file, f"{int(d.dtopo_type):d}",
                             'dtopo_type')
                _warn_unsupported_1d_preprocessing(d)
                continue

            self._out_file.write("\n")
            _write_keyed(self._out_file, _fortran_str(fname), 'dtopo_path')
            _write_keyed(self._out_file, f"{int(d.dtopo_type):d}",
                         'dtopo_type')

            # For NetCDF (type 4), inspect first: the entry's lon_wrap_offset
            # line comes from the file, and the descriptor lines that follow
            # say how Fortran converts the file's time axis (roadmap §2.8).
            _meta = None
            if abs(d.dtopo_type) != 4 and d.time_reference is not None:
                raise ValueError(
                    f"time_reference is set for {d.path}, but it applies "
                    f"only to netCDF dtopo (dtopo_type=4) with a dated time "
                    f"axis; an ASCII file's header gives t0 directly.")
            d._check_assume_units_type(d.dtopo_type)
            if abs(d.dtopo_type) == 4:
                from clawpack.geoclaw import netcdf_utils as _ncutils
                from clawpack.geoclaw.topotools import extract_datum
                with _ncutils.DTopoInspector(
                        fname, time_reference=d.time_reference,
                        assume_units=d.assume_units) as _insp:
                    # A recognized non-meter deformation unit yields a
                    # scale_factor Fortran applies on read.
                    _meta = _insp.inspect_dtopo()
                    # Record an optional vertical datum (informational) for the
                    # consistency check below, if the entry declares none.
                    if datums_found[k] is None:
                        datums_found[k] = extract_datum(
                            *[_insp.ds[v].attrs for v in _insp.ds.data_vars],
                            _insp.ds.attrs)

            _write_preprocessing_block(
                self._out_file, d,
                0.0 if _meta is None else _meta.lon_wrap_offset)
            if _meta is not None:
                _ncutils.DescriptorWriter.write_dtopo_descriptor(
                    self._out_file, _meta)

        # Warn if the dtopo files carry mismatched vertical datums: GeoClaw
        # applies no vertical-datum transformation, so mixing references is a
        # likely error.  Only datums that are actually available are compared.
        datums = sorted({str(v) for v in datums_found if v is not None})
        if len(datums) > 1:
            warnings.warn(
                "dtopo files have mismatched vertical datums (%s). GeoClaw "
                "does not transform between datums; verify the files share a "
                "common vertical reference." % ", ".join(datums),
                UserWarning, stacklevel=2,
            )

        self.data_write()
        self.data_write(value=self.dt_max_dtopo,alt_name='dt_max_dtopo')
        self.close_data_file()


    def read(self, path="dtopo.data", force=False):
        r"""Read a dtopography data file written by write().

        Fills *dtopofiles* with ``dtopotools.DTopoFile`` entries carrying the
        path, dtopo_type and settings of each file, and sets *dt_max_dtopo*.
        Each key is checked, so a file from an older GeoClaw raises.
        """
        from clawpack.geoclaw.dtopotools import DTopoFile

        reader = _KeyedReader(_read_keyed_lines(path), path)
        num_dtopo_files = int(reader.take('mdtopofiles'))
        self.dtopofiles = []
        for _ in range(num_dtopo_files):
            d = DTopoFile(_parse_str(reader.take('dtopo_path')),
                          int(reader.take('dtopo_type')))
            if reader.peek() == 'crop_extent':        # 2D: settings lines
                _read_settings(reader, d)
            if abs(d.dtopo_type) == 4 and reader.peek() == 'nc_var_name':
                from clawpack.geoclaw import netcdf_utils as _ncutils
                for key in _ncutils.DTOPO_DESCRIPTOR_KEYS:
                    reader.take(key)
            self.dtopofiles.append(d)
        self.dt_max_dtopo = float(reader.take('dt_max_dtopo'))



class ForceDry(clawpack.clawutil.data.ClawData):

    def __init__(self):
        r"""
        A single force_dry array and associated data
        """

        super(ForceDry,self).__init__()
        self.add_attribute('tend',None)
        self.add_attribute('fname','')


class QinitData(clawpack.clawutil.data.ClawData):

    def __init__(self):

        super(QinitData,self).__init__()

        # Qinit data
        self.add_attribute('qinit_type',0)
        self.add_attribute('qinitfiles',[])
        self.add_attribute('variable_eta_init',False)
        self.add_attribute('force_dry_list',[])
        self.add_attribute('num_force_dry',0)

    def write(self,data_source='setrun.py', out_file='qinit.data'):

        # Initial perturbation
        self.open_data_file(out_file, data_source)
        self.data_write('qinit_type')

        # Perturbation requested
        if self.qinit_type == 0:
            pass
        else:
            # Check to see if each qinit file is present and then write the data
            for tfile in self.qinitfiles:

                if len(tfile) == 3:
                    w = '\n  *** WARNING: qinit specs changed in v5.8.0 -- ' + \
                          'Flag level info now ignored'
                    warnings.warn(w, UserWarning)
                    tfile = [tfile[-1]]  # drop minlevel,maxlevel
                elif len(tfile) == 1:
                    pass  # now expect only filename
                else:
                    raise ValueError('Unexpected len(tfile) = %i' % len(tfile))

                # if path is relative in setrun, assume it's relative to the
                # same directory that out_file comes from
                fname = os.path.abspath(os.path.join(os.path.dirname(out_file),tfile[-1]))
                self._out_file.write("\n'%s' \n" % fname)
        # else:
        #     raise ValueError("Invalid qinit_type parameter %s." % self.qinit_type)


        self.data_write('variable_eta_init')

        self.num_force_dry = len(self.force_dry_list)
        self.data_write('num_force_dry')

        for force_dry in self.force_dry_list:

            # if path is relative in setrun, assume it's relative to the
            # same directory that out_file comes from
            fname = os.path.abspath(os.path.join(os.path.dirname(out_file),\
                    force_dry.fname))
            self._out_file.write("\n'%s' \n" % fname)
            self._out_file.write("%.3f \n" % force_dry.tend)


        self.close_data_file()


# =============================================================================
#  Meteorological forcing selection registry
#
#  Single source of truth mapping the met-forcing *family* + *subtype* to the
#  legacy signed-integer ``storm_specification_type`` encoding still carried on
#  the ``surge.data`` wire.  See met_forcing_refactor.md Sections 7 and 9.
#
#  family:  "parametric" - analytic model with a storm center/track;
#           "gridded"    - file-backed wind/pressure fields (no center);
#           "none"       - forcing off.
#
#  Each parametric subtype maps to that model's historical integer code; the
#  single gridded subtype maps to -1 and "none" to 0.  The gridded ASCII/NetCDF
#  distinction is NOT on this wire - it lives as ``file_format`` in the .storm
#  descriptor (see surge/gridded.py and gridded_met_forcing_module.f90).

# canonical subtype -> (family, legacy integer code)
forcing_subtype_registry = {"holland80":        ("parametric",  1),
                            "holland2008":      ("parametric",  8),
                            "holland2010":      ("parametric",  2),
                            "cle":              ("parametric",  3),
                            "slosh":            ("parametric",  4),
                            "rankine":          ("parametric",  5),
                            "modified_rankine": ("parametric",  6),
                            "demaria":          ("parametric",  7),
                            "willoughby":       ("parametric",  9),
                            "gridded":          ("gridded",    -1),
                            "none":             ("none",        0),
                           }

# Historical / alternate spellings -> canonical subtype.  Lookups are
# case-folded, so only spellings that differ by more than case need listing
# here.  These keep existing setrun.py scripts working unchanged.
forcing_subtype_aliases = {"holland08":        "holland2008",
                           "holland10":        "holland2010",
                           "modified-rankine": "modified_rankine",
                           "data":             "gridded",
                          }

# Subtypes recognized by the API but not yet implemented in the Fortran forcing
# code.  Currently empty: all nine parametric models and the gridded path have
# working Fortran implementations.  (The previous ``storm_spec_not_implemented``
# check compared an int against the string 'CLE' and so never fired; CLE is in
# fact implemented in parametric_met_forcing_module.f90, so nothing is blocked here.)
forcing_not_implemented = set()

# Reverse map: legacy integer code -> canonical subtype (each code is unique).
_forcing_code_to_subtype = {code: subtype for subtype, (family, code)
                            in forcing_subtype_registry.items()}


def resolve_forcing_subtype(value):
    r"""Resolve a user-supplied forcing spec to ``(family, subtype, code)``.

    ``value`` may be a canonical subtype string, a historical alias, a legacy
    integer code, or ``None`` (forcing off).  Returns the canonical family
    string, canonical subtype string, and legacy integer code.
    """
    if value is None:
        subtype = "none"
    elif isinstance(value, str):
        subtype = value.lower()
        subtype = forcing_subtype_aliases.get(subtype, subtype)
        if subtype not in forcing_subtype_registry:
            raise ValueError(f"Unknown forcing subtype '{value}'.")
    elif isinstance(value, (int, np.integer)):
        if int(value) not in _forcing_code_to_subtype:
            raise ValueError(f"Unknown forcing specification code '{value}'.")
        subtype = _forcing_code_to_subtype[int(value)]
    else:
        raise TypeError(f"Unknown forcing specification '{value}'.")

    if subtype in forcing_not_implemented:
        raise NotImplementedError(f"Forcing subtype '{subtype}' is not yet "
                                  "implemented.")

    family, code = forcing_subtype_registry[subtype]
    return family, subtype, code


# Storm data
class SurgeData(clawpack.clawutil.data.ClawData):
    r"""Meteorological (storm) forcing parameters written to ``surge.data``.

    Set as ``rundata.surge_data`` in a ``setrun.py`` and written to
    ``surge.data``, which the Fortran ``met_forcing_module`` reads to activate
    and configure wind/pressure forcing.  See :ref:`setrun_surge` for the
    per-attribute reference.

    :Forcing selection:
     The forcing family and subtype are the preferred, explicit way to select a
     model:

     - ``storm_family`` -- ``"parametric"`` (an analytic model with a storm
       center/track), ``"gridded"`` (file-backed wind/pressure fields, e.g.
       OWI/ASCII or NetCDF), or ``"none"`` (forcing off).
     - ``storm_subtype`` -- for a parametric family, a model name such as
       ``"holland80"``, ``"holland2010"``, ``"cle"``, ``"slosh"``,
       ``"rankine"``, ``"modified_rankine"``, ``"demaria"``, or
       ``"willoughby"``; for a gridded family, ``"gridded"``.

     The legacy ``storm_specification_type`` (a model-name string or the signed
     integer code, e.g. ``"holland80"``/``1`` or ``"data"``/``-1``) remains
     fully supported: when ``storm_family``/``storm_subtype`` are unset it is
     resolved through :data:`forcing_subtype_registry`.  All three map to the
     same forcing on the ``surge.data`` wire.

    :Key attributes:
     - ``wind_forcing`` / ``pressure_forcing`` (bool) -- enable the wind and
       pressure source terms.
     - ``drag_law`` (int) -- wind-drag law (0 none, 1 Garratt, 2 Powell).
     - ``wind_index`` / ``pressure_index`` (int) -- 0-based ``aux`` component
       indices for the forcing fields (Fortran indexing is +1).
     - ``storm_time_scale`` (float) -- multiplicative scale on the storm time
       axis (>1 slower, <1 faster).
     - ``t_ramp_on`` / ``t_ramp_off`` (float) -- seconds over which the forcing
       ramps on after ``t0`` and off before ``tfinal`` (0 disables).
     - ``rotation_override`` (int/str) -- override the hemisphere-based storm
       rotation sense.
     - ``wind_refine`` / ``R_refine`` (list/bool) -- AMR refinement thresholds
       on wind speed and (parametric only) distance to the storm center.
     - ``storm_file`` (str) -- path to the storm track file or gridded
       descriptor.

    See :ref:`storm_module` for the Python storm/track object model and
    :ref:`surgedata` for storm data sources.
    """

    # Legacy name/alias -> integer mapping, derived from the canonical
    # forcing_subtype_registry above.  Retained (with the historical spellings)
    # as a backwards-compatibility view; new code should prefer
    # storm_family/storm_subtype and resolve_forcing_subtype().
    storm_spec_dict_mapping = {None: 0,
                               **{sub: code for sub, (fam, code)
                                  in forcing_subtype_registry.items()},
                               **{alias: forcing_subtype_registry[canon][1]
                                  for alias, canon
                                  in forcing_subtype_aliases.items()},
                              }
    storm_spec_not_implemented = forcing_not_implemented

    def __init__(self):
        super(SurgeData, self).__init__()

        # Source term controls
        self.add_attribute('wind_forcing', False)
        self.add_attribute('drag_law', 1)
        self.add_attribute('pressure_forcing', False)
        self.add_attribute('rotation_override', 0)

        # Algorithm parameters - Indexing is python based
        self.add_attribute("wind_index", 4)
        self.add_attribute("pressure_index", 6)
        self.add_attribute("display_landfall_time", False)

        # Model-storm time scaling and temporal onset/cutoff ramp.
        # storm_time_scale: >1 slower, <1 faster (model storms; data storms
        #   carry their own scale in the .storm descriptor).
        # t_ramp_on / t_ramp_off: seconds over which the wind/pressure forcing
        #   ramps on after t0 and off before tfinal (0 = no ramp).
        self.add_attribute("storm_time_scale", 1.0)
        self.add_attribute("t_ramp_on", 0.0)
        self.add_attribute("t_ramp_off", 0.0)

        # AMR parameters
        self.add_attribute('wind_refine', [20.0,40.0,60.0])
        self.add_attribute('R_refine', [60.0e3, 40e3, 20e3])

        # Storm / met-forcing selection.
        #
        # Preferred API: storm_family ("parametric" | "gridded" | "none") plus
        # storm_subtype (a model name for parametric, "gridded" for gridded).
        # These default to None; when unset, write() falls back to the legacy
        # storm_specification_type (string or integer), which is retained as a
        # plain stored attribute for backwards compatibility.  See the
        # forcing_subtype_registry above and met_forcing_refactor.md Section 7.
        self.add_attribute('storm_family', None)
        self.add_attribute('storm_subtype', None)
        self.add_attribute('storm_type', None)  # Backwards compatibility
        self.add_attribute('storm_specification_type', 0) # Legacy selection
        self.add_attribute("storm_file", None) # File containing data

    def read(self, path: Path=Path("surge.data"), force: bool=False):
        """Read surge data file"""

        with Path(path).open() as data_file:
            # Header
            data_file.readline()
            data_file.readline()
            data_file.readline()
            data_file.readline()
            data_file.readline()
            data_file.readline()

            self.wind_forcing = bool(data_file.readline())
            self.drag_law = int(data_file.readline().split("=:")[0])
            self.pressure_forcing = bool(data_file.readline().split("=:")[0])
            self.rotation_override = data_file.readline().split("=:")[0]
            data_file.readline()

            self.wind_index = int(data_file.readline().split("=:")[0]) - 1
            self.pressure_index = int(data_file.readline().split("=:")[0]) - 1
            self.display_landfall_time = bool(data_file.readline().split("=:")[0])
            self.storm_time_scale = float(data_file.readline().split("=:")[0])
            self.t_ramp_on = float(data_file.readline().split("=:")[0])
            self.t_ramp_off = float(data_file.readline().split("=:")[0])
            data_file.readline()

            # AMR parameters
            self.wind_refine = self._parse_value(data_file.readline().split("=:")[0])
            self.R_refine = self._parse_value(data_file.readline().split("=:")[0])
            data_file.readline()

            # Storm / met-forcing selection (family + subtype tokens).
            self.storm_family = data_file.readline().split("=:")[0].strip()[1:-1]
            self.storm_subtype = data_file.readline().split("=:")[0].strip()[1:-1]
            # Populate the legacy integer selector for backwards compatibility.
            _, _, self.storm_specification_type = \
                resolve_forcing_subtype(self.storm_subtype)
            line = data_file.readline().split("=:")[0]
            if line.strip()[0] == "'":
                self.storm_file = line.strip()[1:-1]
            else:
                raise IOError("Error reading storm file name.")


    def write(self, out_file='surge.data', data_source="setrun.py"):
        """Write out the data file to the path given"""

        # print "Creating data file %s" % out_file
        self.open_data_file(out_file,data_source)

        self.data_write('wind_forcing', description='(Wind source term used)')
        self.data_write('drag_law', description='(Type of drag law to use)')
        self.data_write('pressure_forcing',
                        description="(Pressure source term used)")
        if isinstance(self.rotation_override, str):
            if self.rotation_override.lower() == "normal":
                self.rotation_override = 0
            elif "n" in self.rotation_override.lower():
                self.rotation_override = 1
            elif "s" in self.rotation_override.lower():
                self.rotation_override = 2
            else:
                raise ValueError("Unknown rotation_override specification.")
        else:
            self.rotation_override = int(self.rotation_override)
        self.data_write('rotation_override',
                        description="(Override storm rotation)")
        self.data_write()

        self.data_write("wind_index", value=self.wind_index + 1,
                        description="(Index into aux array - fortran indexing)")
        self.data_write("pressure_index", value=self.pressure_index +  1,
                        description="(Index into aux array - fortran indexing)")
        self.data_write("display_landfall_time",
                        description='(Display time relative to landfall)')
        self.data_write("storm_time_scale",
                        description='(Model storm time scale: >1 slower, <1 faster)')
        self.data_write("t_ramp_on",
                        description='(Temporal onset ramp width in seconds)')
        self.data_write("t_ramp_off",
                        description='(Temporal cutoff ramp width in seconds)')
        self.data_write()

        # AMR storm refinement criteria
        # Handle older style of refinement for turning it off, F -> None
        if isinstance(self.wind_refine, bool):
            if not self.wind_refine:
                self.wind_refine = None
        if isinstance(self.R_refine, bool):
            if not self.R_refine:
                self.R_refine = None

        if isinstance(self.wind_refine, float):
            self.wind_refine = [self.wind_refine]
        self.data_write('wind_refine', description='(Wind speed refinement criteria)')
        if isinstance(self.R_refine, float):
            self.R_refine = [self.R_refine]
        self.data_write('R_refine', description='(Distance-to-center refinement criteria)')
        self.data_write()

        # Storm / met-forcing selection.
        #
        # Resolve to a canonical (family, subtype) pair.  The preferred inputs
        # are storm_family/storm_subtype; when unset we fall back to the legacy
        # storm_specification_type (or the deprecated storm_type alias), which
        # may be a name, an alias, or an integer code.
        if self.storm_family is not None or self.storm_subtype is not None:
            # storm_subtype is authoritative; family is validated for
            # consistency if the caller also supplied it.
            if self.storm_subtype is None:
                raise ValueError("storm_family set without storm_subtype.")
            family, subtype, _ = resolve_forcing_subtype(self.storm_subtype)
            if (self.storm_family is not None
                    and self.storm_family.lower() != family):
                raise ValueError(
                    f"storm_family '{self.storm_family}' is inconsistent with "
                    f"storm_subtype '{self.storm_subtype}' (family {family}).")
        else:
            legacy = self.storm_type if self.storm_type is not None \
                else self.storm_specification_type
            family, subtype, _ = resolve_forcing_subtype(legacy)

        # Write the explicit family/subtype tokens (quoted single words, read
        # list-directed by the Fortran side; see met_forcing_module.f90).
        self.data_write(name="storm_family", value=family,
                        description="(Forcing family: parametric | gridded | none)")
        self.data_write(name="storm_subtype", value=subtype,
                        description="(Forcing subtype / parametric model)")
        self.data_write(name="storm_file", description='(Path to storm data)')

        self.close_data_file()


#: Canonical alias for :class:`SurgeData` under the meteorological-forcing name.
#: ``clawpack.geoclaw.met`` re-exports this as ``MetData``.  The on-disk file is
#: still written as ``surge.data`` (unchanged wire contract with the Fortran).
MetData = SurgeData


class FrictionData(clawpack.clawutil.data.ClawData):
    r"""Data class representing complex variable friction"""

    def __init__(self):
        r""""""

        super(FrictionData, self).__init__()

        # Variable friction support
        self.add_attribute('variable_friction', False)

        # Index where the variable friction field is stored (Python indexed)
        self.add_attribute('friction_index', 3)

        # Region support
        self.add_attribute('friction_regions', [])

        # File support
        self.add_attribute('friction_files', [])


    def read(self, path="friction.data", force=False):
        r"""Read friction data file"""

        with open(os.path.abspath(path), 'r') as data_file:
            # Header
            data_file.readline()
            data_file.readline()
            data_file.readline()
            data_file.readline()
            data_file.readline()
            data_file.readline()

            # Generic data
            self.variable_friction = _parse_bool(
                data_file.readline().split("=:")[0])
            # Written with Fortran (1-based) indexing, see write()
            self.friction_index = int(data_file.readline().split("=:")[0]) - 1
            data_file.readline()

            self.friction_regions = []
            self.friction_files = [] # Is not supported
            # write() only writes the regions when variable friction is on
            if not self.variable_friction:
                return

            num_regions = int(data_file.readline().split("=:")[0])
            data_file.readline()
            # Regions -- parse only the value, not the "=: name" that follows
            def read_value():
                return self._parse_value(data_file.readline().split("=:")[0])

            for n in range(num_regions):
                lower = read_value()
                upper = read_value()
                depths = read_value()
                coeff = read_value()
                self.friction_regions.append([lower, upper, depths, coeff])
                data_file.readline()


    def write(self, out_file='friction.data', data_source='setrun.py'):

        self.open_data_file(out_file, data_source)

        self.data_write('variable_friction',
                        description="(method for setting variable friction)")
        self.data_write('friction_index', value=self.friction_index + 1,
                        description=("(Index into aux array ",
                                     "- fortran indexing)"))
        self.data_write()
        if self.variable_friction:
            # Region based friction
            self.data_write(value=len(self.friction_regions),
                            alt_name='num_friction_regions',
                            description="(Friction Regions)")
            self.data_write()
            for region in self.friction_regions:
                self.data_write(value=region[0], alt_name="lower")
                self.data_write(value=region[1], alt_name="upper")
                self.data_write(value=region[2], alt_name="depths")
                self.data_write(value=region[3],
                                alt_name="manning_coefficients")
                self.data_write()

            # File based friction
            self.data_write(value=len(self.friction_files),
                            alt_name='num_friction_files')
            for friction_file in self.friction_files:
                # if path is relative in setrun, assume it's relative to the
                # same directory that out_file comes from
                fname = os.path.abspath(os.path.join(os.path.dirname(out_file),
                                                     friction_file))
                self._out_file.write("'%s' %s\n " % fname)

        self.close_data_file()


class MultilayerData(clawpack.clawutil.data.ClawData):
    r"""
    Multilayer SWE data object
    """

    def __init__(self):
        super(MultilayerData, self).__init__()

        # Physics parameters
        self.add_attribute('num_layers', 1)
        self.add_attribute('rho', [1025.0, 1028.0])
        self.add_attribute('eta', [0.0, -200.0])
        self.add_attribute('wave_tolerance', [1.e-1, 1.e-1])

        # Algorithm parameters
        self.add_attribute('eigen_method', 4)
        self.add_attribute('inundation_method', 2)
        self.add_attribute('check_richardson', True)
        self.add_attribute('richardson_tolerance', 0.95)
        self.add_attribute('layer_index', 8)

        # Need to adjust refinement module for this, dry_limit is in geodata
        self.add_attribute('wave_tolerance', [1e-1, 2e-1])
        self.add_attribute('dry_limit', False)

    def write(self, out_file='multilayer.data', datasource="setrun.py"):

        self.open_data_file(out_file, datasource)

        self.data_write('num_layers', description='(Number of layers)')
        self.data_write('eta',
                        description='(Initial top surface of each layer)')
        self.data_write('wave_tolerance',
                        description=('(Tolerance of surface perturbation per',
                                     ' layer, used for refinement criteria)'))
        self.data_write('layer_index', value=self.layer_index + 1,
                        description=("(Index into aux array -",
                                     " fortran indexing)"))
        self.data_write(None)
        self.data_write('check_richardson',
                        description="(Check Richardson number)")
        self.data_write('richardson_tolerance',
                        description='(Tolerance for Richardson number)')
        self.data_write('eigen_method',
                        description='(Method for calculating eigenspace)')
        self.data_write('inundation_method',
                        description=('(Method for calculating inundation ',
                                     'eigenspace)'))
        self.close_data_file()



class BoussData(clawpack.clawutil.data.ClawData):
    r"""
     data object for Boussinesq info in 2D geoclaw

    """
    def __init__(self):
        super(BoussData,self).__init__()

        self.add_attribute('bouss_equations',2)
        self.add_attribute('bouss_min_level', 1)
        self.add_attribute('bouss_max_level', 10)
        self.add_attribute('bouss_min_depth', 10.)
        self.add_attribute('bouss_solver', 1)  # GMRES
        self.add_attribute('bouss_tstart', 0.)

    def write(self,out_file='bouss.data',data_source='setrun.py'):

        self.open_data_file(out_file,data_source)
        self.data_write('bouss_equations', description='0=SWE, 1=MS, 2=SGN')
        self.data_write('bouss_min_level',
                        description='coarsest level to apply bouss')
        self.data_write('bouss_max_level',
                        description='finest level to apply bouss')
        self.data_write('bouss_min_depth',
                        description='depth to switch to SWE')
        self.data_write('bouss_solver', description='1=GMRES, 2=Pardiso, 3=PETSc')
        self.data_write('bouss_tstart', description='time to switch from SWE')

        self.close_data_file()


# ==================================
# data objects for 1d_classic code
# ==================================


#  Gauge data object removed, version from amrclaw works in 1d
#class GaugeData1D(clawpack.clawutil.data.ClawData):


class GridData1D(clawpack.clawutil.data.ClawData):
    r"""
    1D data object for grid info

    """
    def __init__(self):
        super(GridData1D,self).__init__()

        self.add_attribute('grid_type',0)
        self.add_attribute('fname_celledges',None)
        self.add_attribute('monitor_fgmax',False)
        self.add_attribute('monitor_runup',False)
        self.add_attribute('monitor_total_zeta',False)

    def write(self,out_file='grid.data',data_source='setrun.py'):

        self.open_data_file(out_file,data_source)

        self.data_write('grid_type')
        if self.grid_type == 2:
            if self.fname_celledges is None:
                self.fname_celledges = 'celledges.txt'
                print('*** grid_type ==2 and fname_celledges not specified,')
                print('*** using celledges.txt')
            # if path is relative in setrun, assume it's relative to the
            # same directory that out_file comes from
            fname = os.path.abspath(os.path.join(os.path.dirname(out_file),
                                    self.fname_celledges))
            self._out_file.write("\n'%s'   =: fname_celledges\n " % fname)

        self._out_file.write("\n%s   =: monitor_fgmax" \
                             % str(self.monitor_fgmax)[0])
        self._out_file.write("\n%s   =: monitor_runup" \
                             % str(self.monitor_runup)[0])
        self._out_file.write("\n%s   =: monitor_total_zeta" \
                             % str(self.monitor_total_zeta)[0])
        self.close_data_file()

    def read(self, path, force=False):
        with open(os.path.abspath(path), 'r') as data_file:
            for line in data_file:
                if "=:" in line:
                    value, tail = line.split("=:")
                    varname = tail.split()[0]
                    if varname == 'grid_type':
                        self.grid_type = int(value)
                    elif varname == 'fname_celledges':
                        self.fname_celledges = value.strip()


class BoussData1D(clawpack.clawutil.data.ClawData):
    r"""
    1D data object for Boussinesq info

    """
    def __init__(self):
        super(BoussData1D,self).__init__()

        self.add_attribute('bouss_equations',2)
        self.add_attribute('bouss_min_depth',20.)

    def write(self,out_file='bouss.data',data_source='setrun.py'):

        self.open_data_file(out_file,data_source)

        self.data_write('bouss_equations')
        self.data_write('bouss_min_depth')

        self.close_data_file()
