#!/usr/bin/env python
# encoding: utf-8
r"""
Extensible format-reader seam for GeoClaw gridded input.

Every gridded input product (topography and, in later work, moving topography /
dtopo and gridded met forcing) needs to ingest a lat/lon-or-Cartesian grid from
one of several on-disk formats.  Rather than let each product hard-code a
``topo_type``/format ``if/elif`` ladder, the format-specific *reading* lives in
a small family of :class:`GriddedReader` adapters registered here.  A product
asks :func:`get_reader` for the reader that handles a given ``topo_type`` and
calls :meth:`GriddedReader.read_window`; all shared post-processing (unit /
fill / preprocessing handling) stays in the product.

This is the single place a new format (GeoTIFF today, zarr later) is added: write
an adapter and register it.  Formats the Fortran core cannot read natively
(GeoTIFF, zarr) are *ingest-only* -- read into memory here, then written back out
as NetCDF (type 4) or ASCII (type 3) for the simulation.

Adapters are intentionally thin wrappers over the existing, tested read paths;
this module concentrates the *dispatch*, not new I/O logic.
"""

from __future__ import annotations

import dataclasses
from typing import Optional

import numpy

from clawpack.geoclaw import coordinate_tools


# Sentinel distinguishing "reader did not produce this field" from a produced
# ``None`` (e.g. the NetCDF reader always resolves a datum, which may be None).
_UNSET = object()


@dataclasses.dataclass
class GridData:
    r"""Raw grid returned by a :class:`GriddedReader`.

    ``x``/``y`` are 1-D coordinate arrays (ascending, S->N for ``y``); ``Z`` is
    the 2-D field in ``(y, x)`` order.  ``delta`` and ``datum`` are optional
    extras a reader may resolve; left unset otherwise so the caller keeps its
    existing value.
    """
    x: numpy.ndarray
    y: numpy.ndarray
    Z: numpy.ndarray
    delta: Optional[tuple] = None
    datum: object = _UNSET
    #: Units the *file* declared for ``Z``, resolved by the reader (already
    #: accounting for any caller-supplied ``assume_units``).  ``None`` means the
    #: format cannot declare units at all -- ASCII has no header field for them
    #: -- and the product then falls back to ``assume_units`` or the contract
    #: unit.  Readers *report* units; converting is the product's job, so that
    #: one implementation serves every format.
    source_units: Optional[str] = None
    #: Variable the units came from, for diagnostics.  ASCII has no such name.
    var_name: Optional[str] = None


class GriddedReader:
    r"""Base class for a format adapter.

    Subclasses declare the ``topo_types`` they handle and implement
    :meth:`read_window`, which returns a :class:`GridData` for the *topo*
    context (its ``path`` and ``topo_type``) and the *settings* of this read
    (``crop_extent``, ``coarsen``, ``buffer``, ``align``, ``x_shift``,
    ``y_shift``, ``z_shift``, ``negate_z``; see ``Topography.read``).
    """

    #: ``abs(topo_type)`` values this reader handles.
    topo_types: frozenset = frozenset()

    #: True when :meth:`read_window` already applies the caller's
    #: crop/coarsen/buffer/align while reading, so the caller must NOT run its
    #: own crop afterward (doing so would coarsen twice).
    applies_preprocessing: bool = False

    def read_window(self, topo, settings, *, nc_params=None) -> GridData:
        raise NotImplementedError


class ASCIIReader(GriddedReader):
    r"""ASCII DEM formats: type 1 (x y z columns) and types 2/3 (headered grid).

    Reads the whole file; the caller applies crop/coarsen/buffer/align to the
    in-memory arrays afterward (``applies_preprocessing`` is False).
    """

    topo_types = frozenset({1, 2, 3})

    def read_window(self, topo, settings, *, nc_params=None) -> GridData:
        if abs(topo.topo_type) == 1:
            return self._read_type1(topo, settings)
        return self._read_type23(topo)

    def _read_type1(self, topo, settings) -> GridData:
        import warnings
        warnings.warn(
            "topo_type=1 is deprecated. Convert to topo_type=2, 3, or 4:\n"
            "  topo.read()  # load the type-1 file\n"
            "  topo.write('output.tt2', topo_type=2)  # save as type 2\n"
            "Note: topo_type=1 assumes regularly spaced data. Genuinely "
            "unstructured (scattered) point data must be gridded externally "
            "(e.g., scipy.interpolate, GMT) before use with GeoClaw.",
            DeprecationWarning,
            stacklevel=2,
        )
        _preprocessing_requested = (
            settings.crop_extent is not None
            or settings.coarsen != 1
            or settings.buffer != 0
            or settings.align is not None
            or settings.x_shift != 0.0
            or settings.y_shift != 0.0
            or settings.z_shift != 0.0
            or settings.negate_z
        )
        if _preprocessing_requested:
            raise NotImplementedError(
                "Preprocessing attributes (crop_extent, coarsen, buffer, align, "
                "shift) are not supported for topo_type=1. Convert to type 2/3/4 first:\n"
                "  topo_raw = Topography(path=self.path, topo_type=1)\n"
                "  topo_raw.read()\n"
                "  topo_raw.write('converted.tt2', topo_type=2)"
            )
        data = numpy.loadtxt(topo.path)
        N = [0, 0]
        y0 = data[0, 1]
        for (n, y) in enumerate(data[1:, 1]):
            if y != y0:
                N[1] = n + 1
                break
        N[0] = data.shape[0] // N[1]

        x = data[:N[1], 0]
        y = data[::N[1], 1]
        Z = numpy.flipud(data[:, 2].reshape(N))
        dx = x[1] - x[0]
        dy = y[1] - y[0]
        return GridData(x=x, y=y, Z=Z, delta=(dx, dy))

    def _read_type23(self, topo) -> GridData:
        # read_header sets topo._extent, _x, _y, _delta, grid_registration.
        N = topo.read_header()
        if abs(topo.topo_type) == 2:
            # Single column, reshape it.
            Z = numpy.loadtxt(topo.path, skiprows=6).reshape(N[1], N[0])
            Z = numpy.flipud(Z)
        else:  # abs(topo.topo_type) == 3
            # Read starting at the top-left corner.
            Z = numpy.flipud(numpy.loadtxt(topo.path, skiprows=6))
        return GridData(x=topo._x, y=topo._y, Z=Z, delta=topo._delta)


class NetCDFReader(GriddedReader):
    r"""CF-compliant NetCDF DEM (type 4), read via netcdf_utils.TopoInspector.

    Unlike :class:`ASCIIReader` this applies the caller's crop/coarsen/buffer/
    align *while reading*, pushing the window down to the NetCDF hyperslab so a
    global DEM is never materialized in full (``applies_preprocessing`` is
    True).  The window comes from the same ``_crop_indices`` routine
    ``Topography.crop`` uses, so an ASCII read + crop and a NetCDF read of the
    same data produce identical grids.
    """

    topo_types = frozenset({4})
    applies_preprocessing = True

    def read_window(self, topo, settings, *, nc_params=None) -> GridData:
        if nc_params is None:
            nc_params = {}
        import warnings

        from clawpack.geoclaw import netcdf_utils as _ncutils
        # Imported as a module (not `from ... import _crop_indices`) so the
        # lookup happens at call time: the crop-pushdown tripwire test
        # monkeypatches topotools._crop_indices and must see the substitution.
        from clawpack.geoclaw import topotools as _topotools
        from clawpack.geoclaw.topotools import extract_datum
        from clawpack.geoclaw.units import (
            convert as _units_convert,
            GEOCLAW_NETCDF_UNITS as _NC_UNITS,
        )

        # Explicit variable name override via nc_params (back-compat 'z_var').
        _var_hint = nc_params.get('z_var', None)
        # Unit of a file with no 'units', treated as if declared; without it
        # such a file is read as meters with a warning (#782).
        _assume_units = nc_params.get('assume_units', None)
        # Opt-out of the post-conversion magnitude sanity check.
        _skip_sanity = nc_params.get('skip_sanity_check', False)

        datum = _UNSET
        with _ncutils.TopoInspector(
            topo.path, var_name=_var_hint, assume_units=_assume_units,
            skip_sanity_check=_skip_sanity,
        ) as inspector:
            if inspector.var_name is None:
                inspector.var_name = inspector._find_topo_var_name()

            # CF coordinate metadata (no fill-value data scan here; fill values
            # are handled by the caller via NaN replacement).
            _meta = inspector.inspect(inspector.var_name)
            # Check/record units; warns if conversion is needed.
            _source_units = inspector._check_topo_units()

            ds = inspector.ds
            _x_name = _meta.x_name
            _y_name = _meta.y_name
            _var_name = inspector.var_name

            # Optional vertical datum (informational only; no transformation).
            datum = extract_datum(ds[_var_name].attrs, ds.attrs)

            # Load 1-D coordinate arrays in full (O(nx)+O(ny), cheap); any N->S
            # flip is applied below after windowing.
            _lon_full = numpy.asarray(ds[_x_name].values, dtype=float)
            _lat_full = numpy.asarray(ds[_y_name].values, dtype=float)

            # Load variable, squeezing singleton non-spatial dims.
            _da = ds[_var_name]
            for _dim in list(_da.dims):
                if _dim not in (_x_name, _y_name):
                    if _da.sizes[_dim] == 1:
                        _da = _da.isel({_dim: 0})
                    else:
                        raise ValueError(
                            f"NetCDF variable '{_var_name}' has non-singleton "
                            f"dimension '{_dim}' (size {_da.sizes[_dim]}).  "
                            f"Cannot load as static topography."
                        )

            # Transpose to (lat, lon) = (y, x) order expected by Topography.
            _da = _da.transpose(_y_name, _x_name)

            # Push the crop+coarsen+align window down to xarray's lazy indexing
            # so the NetCDF backend reads ONLY the final hyperslab.  Otherwise
            # `_da.values` materializes the whole variable (a global DEM is many
            # GB, and CF fill decoding promotes it to float), which is
            # prohibitively slow and can exhaust memory even when the caller
            # asked for a small, coarsened subset.  The window is computed on
            # the cheap 1-D coordinate arrays via _crop_indices -- the SAME
            # routine crop() uses -- so this read matches an ASCII read + crop()
            # of the same data exactly; the caller then skips its post-read
            # crop() (applies_preprocessing is True).
            _nx = _lon_full.size
            _ny = _lat_full.size
            _c = max(int(settings.coarsen), 1)

            # _crop_indices requires ascending coords; build ascending views of
            # the file axes (lon is usually ascending, lat is often N->S).
            _lon_desc = _lon_full[0] > _lon_full[-1]
            _lat_desc = not _meta.y_increasing
            _lon_asc = _lon_full[::-1] if _lon_desc else _lon_full
            _lat_asc = _lat_full[::-1] if _lat_desc else _lat_full

            # crop_extent and align are in domain coordinates, i.e. after
            # x_shift/y_shift, exactly as for an ASCII read, where crop() runs
            # on the already-shifted arrays.  So choose the window on shifted
            # axes; the values read are still the file's, and Topography.read
            # applies the shift to them afterward.
            _xs = float(settings.x_shift)
            _ys = float(settings.y_shift)
            _lon_dom = _lon_asc + _xs
            _lat_dom = _lat_asc + _ys

            if settings.crop_extent is not None:
                _ce = list(settings.crop_extent)
            else:
                # whole file (mirrors crop()'s crop_extent=self.extent)
                _ce = [_lon_dom[0], _lon_dom[-1], _lat_dom[0], _lat_dom[-1]]

            _idx = _topotools._crop_indices(_lon_dom, _lat_dom, _ce, _c,
                                            int(settings.buffer), settings.align)
            if _idx is None:
                # crop_extent misses the file: fall back to the full grid at
                # native resolution (mirrors crop() returning None -> no-op),
                # rather than coarsening the whole file.
                warnings.warn(
                    f"crop_extent {list(_ce)} did not overlap {topo.path}; the "
                    f"full file was read uncropped at native resolution. The "
                    f"Fortran reader treats a non-overlapping crop as fatal.")
                _il, _iu, _jl, _ju = 0, _nx, 0, _ny
                _step = 1
            else:
                _il, _iu, _jl, _ju = _idx
                _step = _c

            # Map each ascending [lo:hi:step] window to a positive-stride slice
            # into the FILE-order axis; descending axes are flipped in memory
            # afterward.
            _x_slice, _lon_vals, _flip_x = coordinate_tools.axis_file_slice(
                _lon_full, _lon_desc, _il, _iu, _step, _nx)
            _y_slice, _lat_vals, _flip_y = coordinate_tools.axis_file_slice(
                _lat_full, _lat_desc, _jl, _ju, _step, _ny)

            _da = _da.isel({_y_name: _y_slice, _x_name: _x_slice})
            _z_vals = numpy.asarray(_da.values, dtype=float)

            # Flip descending axes to ascending (S->N, W->E) in memory.
            if _flip_y:
                _lat_vals = _lat_vals[::-1]
                _z_vals = _z_vals[::-1, :]
            if _flip_x:
                _lon_vals = _lon_vals[::-1]
                _z_vals = _z_vals[:, ::-1]

            # Unit conversion and the magnitude sanity check are deliberately
            # NOT done here.  They are identical for every format, so they live
            # in the product (Topography.read) and this reader only *reports*
            # what the file declared -- which is what lets ASCII, which can
            # declare nothing, go through the same path instead of growing a
            # second implementation.

            # Decoded fill values are already NaN (xarray mask_and_scale); NaN
            # is the in-memory missing-data representation, so they pass through.

        return GridData(x=_lon_vals, y=_lat_vals, Z=_z_vals, datum=datum,
                        source_units=_source_units, var_name=_var_name)


def _open_geotiff_rasterio(path, read_data):
    import rasterio
    with rasterio.open(path) as ds:
        z = ds.read(1) if read_data else None
        return z, ds.height, ds.width, tuple(ds.transform.to_gdal()), ds.nodata


def _open_geotiff_osgeo(path, read_data):
    from osgeo import gdal
    ds = gdal.Open(str(path))
    if ds is None:
        raise IOError("GDAL could not open GeoTIFF file %s" % path)
    band = ds.GetRasterBand(1)
    z = band.ReadAsArray() if read_data else None
    return (z, ds.RasterYSize, ds.RasterXSize, tuple(ds.GetGeoTransform()),
            band.GetNoDataValue())


# Tried in order.  rasterio comes first because its wheels bundle libgdal, so it
# installs with plain pip; the GDAL Python bindings (``osgeo``) need a matching
# system libgdal.
_GEOTIFF_BACKENDS = {
    "rasterio": _open_geotiff_rasterio,
    "osgeo": _open_geotiff_osgeo,
}


def read_geotiff(path, read_data=True, backends=("rasterio", "osgeo")):
    r"""Read band 1 of a GeoTIFF and its grid geometry.

    Returns ``(x, y, Z, delta)`` in :class:`GridData` conventions: ``x``/``y``
    ascending 1-D arrays of **pixel centers**, ``Z`` in ``(y, x)`` order with
    row 0 at the south edge and the file's nodata value replaced by NaN, and
    ``delta = (dx, dy)``.  With ``read_data=False`` the pixel data is not read
    and ``Z`` is ``None``.

    The GDAL geotransform locates pixel *corners* (GDAL already shifts
    ``PixelIsPoint`` files onto the area convention by default), so pixel
    ``(row, col)`` is centered at ``gt[0] + (col + 1/2) gt[1]``,
    ``gt[3] + (row + 1/2) gt[5]``.

    *backends* names the libraries to try, in order (``"rasterio"``,
    ``"osgeo"``).  Rotated/sheared rasters are refused.
    """
    open_errors = []
    for name in backends:
        try:
            z, nrows, ncols, gt, nodata = _GEOTIFF_BACKENDS[name](path,
                                                                   read_data)
            break
        except ImportError as e:
            open_errors.append("%s: %s" % (name, e))
    else:
        raise ImportError(
            "Reading GeoTIFF files (topo_type 5) requires rasterio "
            "(`pip install rasterio`) or the GDAL Python bindings "
            "(`from osgeo import gdal`).  Tried: %s" % "; ".join(open_errors))

    if gt[2] != 0 or gt[4] != 0:
        raise ValueError("GeoTIFF %s has a rotated geotransform %s; only "
                         "north-up rasters are supported." % (path, gt))
    dx, dy = gt[1], abs(gt[5])
    if dx <= 0 or dy == 0:
        raise ValueError("GeoTIFF %s has an invalid pixel size in "
                         "geotransform %s." % (path, gt))

    x = gt[0] + (numpy.arange(ncols) + 0.5) * dx
    y = gt[3] + (numpy.arange(nrows) + 0.5) * gt[5]

    Z = None
    if z is not None:
        Z = numpy.asarray(z, dtype=float)
        if nodata is not None and not numpy.isnan(nodata):
            Z[z == nodata] = numpy.nan
    if gt[5] < 0:
        # Usual north-up file: row 0 is the north edge.
        y = y[::-1]
        if Z is not None:
            Z = numpy.flipud(Z)

    return x, y, Z, (dx, dy)


class GeoTIFFReader(GriddedReader):
    r"""GeoTIFF DEM (type 5) via rasterio or GDAL.  Ingest-only: transcode to
    type 3/4 for Fortran.  See :func:`read_geotiff`."""

    topo_types = frozenset({5})

    def read_window(self, topo, settings, *, nc_params=None) -> GridData:
        x, y, Z, delta = read_geotiff(topo.path)
        return GridData(x=x, y=y, Z=Z, delta=delta)


# ---------------------------------------------------------------------------
# Registry
# ---------------------------------------------------------------------------

_REGISTRY: dict[int, GriddedReader] = {}


def register_reader(reader: GriddedReader) -> None:
    r"""Register *reader* for each ``topo_type`` in ``reader.topo_types``."""
    for topo_type in reader.topo_types:
        _REGISTRY[int(topo_type)] = reader


def get_reader(topo_type) -> GriddedReader:
    r"""Return the registered :class:`GriddedReader` for *topo_type*.

    Dispatch is by ``abs(topo_type)`` (the sign only flips the elevation
    convention, handled by the caller).  Raises ``IOError`` for an unknown type.
    """
    try:
        return _REGISTRY[abs(int(topo_type))]
    except (KeyError, TypeError, ValueError):
        raise IOError("Unrecognized topo_type: %s" % topo_type)


register_reader(ASCIIReader())
register_reader(NetCDFReader())
register_reader(GeoTIFFReader())
