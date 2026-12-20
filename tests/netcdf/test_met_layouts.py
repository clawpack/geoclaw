"""
Unsupported gridded met data layouts are rejected when the descriptor is
written, with a message that names the layout.

GeoClaw reads gridded met forcing only on a rectilinear grid: two 1-D
coordinate axes, all fields on the same nodes (dev/design/
gridded_met_interp_theory.md, sections 1.5 and 1.6).  These layouts used to be
accepted silently (rotated pole) or to fail with an unrelated message
(curvilinear and unstructured coordinates).  The longitude seam inside the
domain is caught later, by the Fortran axis check in ``set_storm``.
"""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from clawpack.geoclaw.met.gridded import GriddedMetForcing
from clawpack.geoclaw.netcdf_utils import MetInspector

pytestmark = [pytest.mark.python, pytest.mark.netcdf]

_VAR_MAP = {"wind_u": "u10", "wind_v": "v10", "pressure": "msl"}
_NT = 3


def _fields(dims, shape):
    """Plausible constant u10/v10/msl fields on *dims*."""
    return {
        "u10": xr.DataArray(np.full(shape, 5.0, np.float32), dims=dims,
                            attrs={"units": "m/s"}),
        "v10": xr.DataArray(np.full(shape, 5.0, np.float32), dims=dims,
                            attrs={"units": "m/s"}),
        "msl": xr.DataArray(np.full(shape, 101325.0, np.float32), dims=dims,
                            attrs={"units": "Pa"}),
    }


def _finish(ds):
    """Integer-seconds time axis, as make_met_dataset writes it."""
    ds["time"].encoding["units"] = "seconds since 2020-01-01"
    ds["time"].encoding["dtype"] = "int64"
    return ds


def _times():
    return pd.date_range("2020-01-01", periods=_NT, freq="6h")


def _curvilinear():
    """Lambert-conformal-like grid: lon(y, x), lat(y, x), no 1-D lon/lat."""
    ny, nx = 4, 5
    jj, ii = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")
    lon = -80.0 + 0.5 * ii + 0.1 * jj          # rows tilt: not rectilinear
    lat = 30.0 + 0.5 * jj - 0.05 * ii
    ds = xr.Dataset(_fields(("time", "y", "x"), (_NT, ny, nx)),
                    coords={"time": _times(),
                            "lon": (("y", "x"), lon),
                            "lat": (("y", "x"), lat)})
    return _finish(ds)


def _unstructured():
    """Reduced-Gaussian / unstructured: lon and lat along one 'values' dim."""
    n = 12
    ds = xr.Dataset(_fields(("time", "values"), (_NT, n)),
                    coords={"time": _times(),
                            "lon": ("values", np.linspace(-10, 10, n)),
                            "lat": ("values", np.linspace(-5, 5, n))})
    return _finish(ds)


def _rotated_pole(*, via):
    """Rotated-pole grid: 1-D rlon/rlat in rotated degrees.

    *via* = "standard_name": the axes carry CF grid_longitude/grid_latitude.
    *via* = "grid_mapping": plain lon/lat names, but the fields point to a
    rotated_latitude_longitude grid mapping.
    """
    rlon = np.linspace(-5.0, 5.0, 5)
    rlat = np.linspace(-4.0, 4.0, 4)
    if via == "standard_name":
        xname, yname = "rlon", "rlat"
        xattrs = {"axis": "X", "standard_name": "grid_longitude",
                  "units": "degrees"}
        yattrs = {"axis": "Y", "standard_name": "grid_latitude",
                  "units": "degrees"}
    else:
        xname, yname = "lon", "lat"
        xattrs, yattrs = {}, {}
    fields = _fields(("time", yname, xname), (_NT, len(rlat), len(rlon)))
    for var in fields.values():
        var.attrs["grid_mapping"] = "rotated_pole"
    fields["rotated_pole"] = xr.DataArray(
        np.int32(0), attrs={"grid_mapping_name": "rotated_latitude_longitude",
                            "grid_north_pole_latitude": 39.25,
                            "grid_north_pole_longitude": -162.0})
    ds = xr.Dataset(fields,
                    coords={"time": _times(),
                            xname: (xname, rlon, xattrs),
                            yname: (yname, rlat, yattrs)})
    return _finish(ds)


def _staggered():
    """Arakawa-C-like: v10 on its own latitude nodes (lat_v)."""
    lon = np.linspace(-10.0, 10.0, 5)
    lat = np.linspace(-8.0, 8.0, 4)
    lat_v = 0.5 * (lat[:-1] + lat[1:])
    fields = _fields(("time", "lat", "lon"), (_NT, len(lat), len(lon)))
    fields["v10"] = xr.DataArray(
        np.full((_NT, len(lat_v), len(lon)), 5.0, np.float32),
        dims=("time", "lat_v", "lon"), attrs={"units": "m/s"})
    ds = xr.Dataset(fields, coords={"time": _times(), "lon": lon, "lat": lat,
                                    "lat_v": lat_v})
    return _finish(ds)


def _axes(lon, lat):
    ds = xr.Dataset(_fields(("time", "lat", "lon"), (_NT, len(lat), len(lon))),
                    coords={"time": _times(), "lon": lon, "lat": lat})
    return _finish(ds)


def _inspect(path):
    with MetInspector(path, variable_map=_VAR_MAP) as insp:
        return insp.inspect_met()


# ============================================================
# Unsupported layouts
# ============================================================

@pytest.mark.parametrize("build, match", [
    pytest.param(_curvilinear, r"2-D.*curvilinear", id="curvilinear"),
    pytest.param(_unstructured, r"unstructured|reduced", id="unstructured"),
    pytest.param(lambda: _rotated_pole(via="standard_name"), r"rotated",
                 id="rotated-standard_name"),
    pytest.param(lambda: _rotated_pole(via="grid_mapping"), r"rotated",
                 id="rotated-grid_mapping"),
    pytest.param(_staggered, r"stagger", id="staggered"),
])
def test_unsupported_layout_raises(met_file_factory, build, match):
    """Each layout is rejected with a message naming it and asking for a regrid."""
    path = met_file_factory(ds=build())
    with pytest.raises(ValueError, match=match) as err:
        _inspect(path)
    if "stagger" not in match:
        assert "rectilinear" in str(err.value)


@pytest.mark.parametrize("lon, lat, match", [
    pytest.param(np.array([10.0, 5.0, 0.0, -5.0]), np.linspace(-8, 8, 4),
                 r"longitude.*strictly increasing", id="lon-descending"),
    pytest.param(np.array([0.0, 5.0, 5.0, 10.0]), np.linspace(-8, 8, 4),
                 r"longitude.*strictly increasing", id="lon-repeated"),
    pytest.param(np.linspace(-10, 10, 4), np.array([0.0, 4.0, 2.0, 8.0]),
                 r"latitude.*monotone", id="lat-not-monotone"),
    pytest.param(np.array([0.0]), np.linspace(-8, 8, 4),
                 r"longitude.*at least 2", id="lon-single-point"),
])
def test_bad_axis_raises(met_file_factory, lon, lat, match):
    """Axes the Fortran set_storm check would stop on are caught at write time."""
    path = met_file_factory(ds=_axes(lon, lat))
    with pytest.raises(ValueError, match=match):
        _inspect(path)


# ============================================================
# Supported layouts still pass
# ============================================================

@pytest.mark.parametrize("lon, lat", [
    pytest.param(np.linspace(-10, 10, 5), np.linspace(-8, 8, 4),
                 id="uniform"),
    pytest.param(np.linspace(-10, 10, 5), np.linspace(8, -8, 4),
                 id="lat-descending"),
    pytest.param(np.array([-10.0, -9.0, -6.0, 0.0, 10.0]),
                 np.array([-8.0, -7.5, 0.0, 8.0]), id="non-uniform"),
    pytest.param(np.linspace(0.0, 359.0, 6), np.linspace(-8, 8, 4),
                 id="lon-0-360"),
    pytest.param(np.array([300.0, 330.0, 359.0, 20.0, 60.0]),
                 np.linspace(-8, 8, 4), id="lon-0-360-across-greenwich"),
])
def test_rectilinear_passes(met_file_factory, lon, lat):
    """Rectilinear grids pass, uniform or not, either latitude direction."""
    meta = _inspect(met_file_factory(ds=_axes(lon, lat)))
    assert meta.x_name == "lon" and meta.y_name == "lat"


def test_check_runs_when_descriptor_is_written(met_file_factory, tmp_path):
    """The user-facing entry point: GriddedMetForcing.write_data raises."""
    forcing = GriddedMetForcing()
    forcing.file_format = "netcdf"
    forcing.file_paths = [met_file_factory(ds=_curvilinear())]
    forcing.time_offset = np.datetime64("2020-01-01T00:00:00")
    with pytest.raises(ValueError, match="curvilinear"):
        forcing.write_data(tmp_path / "met.storm", var_mapping=_VAR_MAP)
