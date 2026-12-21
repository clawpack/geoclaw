#!/usr/bin/env python
# encoding: utf-8
"""``assume_units`` from ``setrun.py``: TopoFile, DTopoFile and met forcing.

The inspectors have always taken ``assume_units`` for a netCDF variable with no
``units`` attribute, but nothing in ``setrun.py`` could reach them: the writers
built their inspectors without it.  These tests pin the setrun path through the
same writers ``make data`` uses (dev/design/units_policy.md, rule 2):

* the stated unit silences the missing-units warning (topo/dtopo) or replaces
  the refusal (met);
* a converting unit reaches Fortran as the descriptor's ``scale_factor``, and
  agrees with what ``TopoFile.read()`` returns in Python;
* a declared ``units`` attribute still wins;
* the setting is refused where it cannot reach Fortran (ASCII files, and a
  caller-supplied met inspector).
"""

import re
import warnings

import numpy as np
import pytest

from clawpack.geoclaw import topotools, dtopotools
from clawpack.geoclaw.data import TopographyData, DTopoData

pytestmark = pytest.mark.python


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

def _write_nc_topo(path, z_value, units=None, x_edges=(-100.0, -99.0),
                   y_edges=(20.0, 21.0), dx=0.125):
    """A cell-centered geographic netCDF topo file with constant *z_value*."""
    xr = pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    x = np.arange(x_edges[0] + dx / 2, x_edges[1], dx)
    y = np.arange(y_edges[0] + dx / 2, y_edges[1], dx)
    attrs = {} if units is None else {"units": units}
    xr.Dataset(
        {"z": (("lat", "lon"), z_value + np.zeros((y.size, x.size)), attrs)},
        coords={
            "lon": ("lon", x, {"units": "degrees_east",
                               "standard_name": "longitude"}),
            "lat": ("lat", y, {"units": "degrees_north",
                               "standard_name": "latitude"}),
        }).to_netcdf(path)
    return path


def _write_nc_dtopo(path, dz_value, units=None):
    """A netCDF dtopo file with constant deformation *dz_value*."""
    xr = pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    x = np.linspace(-100.0, -99.0, 5)
    y = np.linspace(20.0, 21.0, 5)
    t = np.array([0.0, 1.0])
    attrs = {} if units is None else {"units": units}
    xr.Dataset(
        {"dz": (("time", "lat", "lon"),
                dz_value + np.zeros((t.size, y.size, x.size)), attrs)},
        coords={
            "lon": ("lon", x, {"units": "degrees_east",
                               "standard_name": "longitude"}),
            "lat": ("lat", y, {"units": "degrees_north",
                               "standard_name": "latitude"}),
            "time": ("time", t, {"units": "seconds"}),
        }).to_netcdf(path, encoding={"dz": {"_FillValue": None}})
    return path


def _keyed(text, key):
    """Every value written on a ``<value> =: <key>`` line of a .data file."""
    return [line.split("=:")[0].strip() for line in text.splitlines()
            if re.search(rf"=:\s*{key}\b", line)]


def _write_topo(tmp_path, *entries, coordinate_system=2):
    td = TopographyData()
    td.coordinate_system = coordinate_system
    td.topofiles = list(entries)
    out = tmp_path / "topo.data"
    try:
        td.write(out_file=str(out))
    finally:
        if getattr(td, "_out_file", None) is not None:
            td._out_file.close()
    return out.read_text()


def _write_dtopo(tmp_path, *entries):
    dd = DTopoData()
    dd.dtopofiles = list(entries)
    out = tmp_path / "dtopo.data"
    try:
        dd.write(out_file=str(out))
    finally:
        if getattr(dd, "_out_file", None) is not None:
            dd._out_file.close()
    return out.read_text()


# ---------------------------------------------------------------------------
# The setting itself
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("cls", [topotools.TopoFile, dtopotools.DTopoFile])
def test_assume_units_is_a_setting(cls):
    entry = cls("f.nc", 4, assume_units="m")
    assert entry.assume_units == "m"
    assert entry.settings()["assume_units"] == "m"
    assert cls("f.nc", 4).assume_units is None
    assert "assume_units='m'" in repr(entry)
    assert entry != cls("f.nc", 4)


@pytest.mark.parametrize("cls", [topotools.TopoFile, dtopotools.DTopoFile])
@pytest.mark.parametrize("bad", ["mbar", "furlongs", "lat-long", "", 3])
def test_assume_units_refuses_non_vertical_units_when_set(cls, bad):
    with pytest.raises(ValueError, match="assume_units"):
        cls("f.nc", 4, assume_units=bad)


# ---------------------------------------------------------------------------
# Topo
# ---------------------------------------------------------------------------

@pytest.mark.netcdf
def test_topo_assume_m_silences_the_warning(tmp_path):
    path = _write_nc_topo(tmp_path / "t.nc", -100.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        text = _write_topo(tmp_path,
                           topotools.TopoFile(str(path), 4, assume_units="m"))
    assert [float(v) for v in _keyed(text, "nc_scale_factor")] == [1.0]


@pytest.mark.netcdf
def test_topo_without_assume_units_still_warns(tmp_path):
    """The default is unchanged (#782): meters, with a warning."""
    path = _write_nc_topo(tmp_path / "t.nc", -100.0)
    with pytest.warns(UserWarning, match="assuming 'm'"):
        text = _write_topo(tmp_path, topotools.TopoFile(str(path), 4))
    assert [float(v) for v in _keyed(text, "nc_scale_factor")] == [1.0]


@pytest.mark.netcdf
def test_topo_assume_km_writes_the_scale_factor_read_agrees(tmp_path):
    """The factor Fortran applies equals the one TopoFile.read() applies."""
    path = _write_nc_topo(tmp_path / "t.nc", -0.1)
    entry = topotools.TopoFile(str(path), 4, assume_units="km")
    with pytest.warns(UserWarning, match="converting to 'm'"):
        text = _write_topo(tmp_path, entry)
    (scale,) = [float(v) for v in _keyed(text, "nc_scale_factor")]
    assert scale == 1000.0

    with pytest.warns(UserWarning, match="converting to 'm'"):
        topo = entry.read()
    np.testing.assert_allclose(topo.Z, -0.1 * scale)


@pytest.mark.netcdf
def test_topo_declared_units_win_over_assume_units(tmp_path):
    path = _write_nc_topo(tmp_path / "t.nc", -100.0, units="m")
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        text = _write_topo(tmp_path,
                           topotools.TopoFile(str(path), 4, assume_units="km"))
    assert [float(v) for v in _keyed(text, "nc_scale_factor")] == [1.0]


@pytest.mark.netcdf
def test_topo_type_inferred_from_extension(tmp_path):
    """The sandy_2012 spelling: no topo_type, inferred from '.nc'."""
    path = _write_nc_topo(tmp_path / "t.nc", -100.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        text = _write_topo(tmp_path,
                           topotools.TopoFile(path, assume_units="m"))
    assert _keyed(text, "topo_type") == ["4"]


@pytest.mark.netcdf
def test_topo_assume_units_reaches_both_sides_of_a_seam_split(tmp_path):
    """A cross-antimeridian crop is written by topo_entries(), a second
    inspector path; both entries must carry the converted scale."""
    path = _write_nc_topo(tmp_path / "global.nc", -1.0,
                          x_edges=(-180.0, 180.0), y_edges=(-40.0, 0.0),
                          dx=1.0)
    entry = topotools.TopoFile(str(path), 4, assume_units="km",
                               crop_extent=[-190.0, -150.0, -30.0, -10.0])
    with pytest.warns(UserWarning, match="converting to 'm'"):
        text = _write_topo(tmp_path, entry)
    assert text.count("lon_wrap_offset") == 2
    assert [float(v) for v in _keyed(text, "nc_scale_factor")] == [1000.0,
                                                                   1000.0]


def test_topo_ascii_refuses_assume_units(tmp_path):
    t = topotools.Topography()
    t.x = np.linspace(-100.0, -99.0, 5)
    t.y = np.linspace(20.0, 21.0, 5)
    t.Z = -100.0 + np.zeros((5, 5))
    path = tmp_path / "t.tt3"
    t.write(str(path), topo_type=3)

    entry = topotools.TopoFile(str(path), 3, assume_units="m")
    with pytest.raises(ValueError, match="only to netCDF"):
        _write_topo(tmp_path, entry)
    with pytest.raises(ValueError, match="only to netCDF"):
        entry.read()
    # Inferred from the extension, too.
    with pytest.raises(ValueError, match="only to netCDF"):
        topotools.TopoFile(str(path), assume_units="m").read()


def test_topo_1d_warns_that_a_converting_unit_is_ignored():
    from clawpack.geoclaw.data import _warn_unsupported_1d_preprocessing
    with pytest.warns(UserWarning, match="assume_units"):
        _warn_unsupported_1d_preprocessing(
            topotools.TopoFile("t.nc", 4, assume_units="km"))
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        _warn_unsupported_1d_preprocessing(
            topotools.TopoFile("t.nc", 4, assume_units="m"))


# ---------------------------------------------------------------------------
# Dtopo
# ---------------------------------------------------------------------------

@pytest.mark.netcdf
def test_dtopo_assume_m_silences_the_warning(tmp_path):
    path = _write_nc_dtopo(tmp_path / "d.nc", 1.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        text = _write_dtopo(
            tmp_path, dtopotools.DTopoFile(str(path), 4, assume_units="m"))
    assert [float(v) for v in _keyed(text, "nc_scale_factor")] == [1.0]


@pytest.mark.netcdf
def test_dtopo_assume_cm_writes_the_scale_factor(tmp_path):
    path = _write_nc_dtopo(tmp_path / "d.nc", 50.0)
    with pytest.warns(UserWarning, match="converting to 'm'"):
        text = _write_dtopo(
            tmp_path, dtopotools.DTopoFile(str(path), 4, assume_units="cm"))
    assert [float(v) for v in _keyed(text, "nc_scale_factor")] == [0.01]


def test_dtopo_ascii_refuses_assume_units(tmp_path):
    entry = dtopotools.DTopoFile(str(tmp_path / "d.tt3"), 3,
                                 assume_units="m")
    with pytest.raises(ValueError, match="only to netCDF"):
        _write_dtopo(tmp_path, entry)
    with pytest.raises(ValueError, match="only to netCDF"):
        entry.read()


# ---------------------------------------------------------------------------
# Met forcing
# ---------------------------------------------------------------------------

def _write_nc_met(path, pressure_units=None, pressure_value=1013.0):
    """A CF met file whose pressure has *pressure_units* (None to omit)."""
    xr = pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    lon = np.linspace(-80.0, -70.0, 5)
    lat = np.linspace(20.0, 30.0, 4)
    t = np.array([0.0, 3600.0, 7200.0])
    shape = (t.size, lat.size, lon.size)
    p_attrs = {} if pressure_units is None else {"units": pressure_units}
    xr.Dataset(
        {"u10": (("time", "lat", "lon"), np.zeros(shape), {"units": "m/s"}),
         "v10": (("time", "lat", "lon"), np.zeros(shape), {"units": "m/s"}),
         "msl": (("time", "lat", "lon"),
                 pressure_value + np.zeros(shape), p_attrs)},
        coords={
            "lon": ("lon", lon, {"units": "degrees_east",
                                 "standard_name": "longitude"}),
            "lat": ("lat", lat, {"units": "degrees_north",
                                 "standard_name": "latitude"}),
            "time": ("time", t,
                     {"units": "seconds since 2012-10-29T00:00:00"}),
        }).to_netcdf(path)
    return path


def _met_storm(path, file_format="netcdf"):
    from clawpack.geoclaw.met.storm import Storm
    storm = Storm()
    storm.file_format = file_format
    storm.file_paths = [path]
    storm.time_offset = np.datetime64("2012-10-29T00:00")
    return storm


def _pressure_scale(storm_file):
    for line in storm_file.read_text().splitlines():
        if line.strip().startswith("&variable_info") \
                and "geoclaw_role=pressure" in line:
            return float(re.search(r"scale_factor=(\S+)", line).group(1)
                         .rstrip("/"))
    raise AssertionError("no pressure &variable_info line")


@pytest.mark.parametrize("bad", [{"press": "mbar"}, {"pressure": "m"},
                                 {"wind_u": "Pa"}, "mbar"])
def test_met_assume_units_refuses_bad_values_when_set(bad):
    storm = _met_storm("x.nc")
    with pytest.raises(ValueError, match="met_assume_units"):
        storm.met_assume_units = bad


@pytest.mark.netcdf
def test_met_missing_units_still_raises_without_the_setting(tmp_path):
    storm = _met_storm(_write_nc_met(tmp_path / "m.nc"))
    with pytest.raises(ValueError, match="met_assume_units"):
        storm.write_data(tmp_path / "s.storm")


@pytest.mark.netcdf
def test_met_assume_units_converts(tmp_path):
    storm = _met_storm(_write_nc_met(tmp_path / "m.nc"))
    storm.met_assume_units = {"pressure": "mbar"}
    with pytest.warns(UserWarning, match="mbar"):
        storm.write_data(tmp_path / "s.storm")
    assert _pressure_scale(tmp_path / "s.storm") == 100.0


@pytest.mark.netcdf
def test_met_assume_units_overrides_the_format_default(tmp_path):
    """NWS13 documents pressure in mbar; the user's word wins over that."""
    storm = _met_storm(_write_nc_met(tmp_path / "m.nc",
                                     pressure_value=101300.0),
                       file_format="nws13")
    storm.met_assume_units = {"pressure": "Pa"}
    storm.write_data(tmp_path / "s.storm",
                     var_mapping={"wind_u": "u10", "wind_v": "v10",
                                  "pressure": "msl"})
    assert _pressure_scale(tmp_path / "s.storm") == 1.0


@pytest.mark.netcdf
def test_met_declared_units_win_over_assume_units(tmp_path):
    storm = _met_storm(_write_nc_met(tmp_path / "m.nc", pressure_units="Pa",
                                     pressure_value=101300.0))
    storm.met_assume_units = {"pressure": "mbar"}
    storm.write_data(tmp_path / "s.storm")
    assert _pressure_scale(tmp_path / "s.storm") == 1.0


def test_met_assume_units_refused_for_owi(tmp_path):
    storm = _met_storm(tmp_path / "a.PRE", file_format="owi")
    storm.file_paths = [tmp_path / "a.PRE", tmp_path / "a.WIN"]
    storm.met_assume_units = {"pressure": "mbar"}
    with pytest.raises(ValueError, match="only to netCDF"):
        storm.write_data(tmp_path / "s.storm")


@pytest.mark.netcdf
def test_met_assume_units_with_a_caller_inspector_is_refused(tmp_path):
    from clawpack.geoclaw.netcdf_utils import MetInspector
    path = _write_nc_met(tmp_path / "m.nc")
    storm = _met_storm(path)
    storm.met_assume_units = {"pressure": "mbar"}
    with MetInspector(str(path)) as mi:
        with pytest.raises(ValueError, match="met_inspector"):
            storm.write_data(tmp_path / "s.storm", met_inspector=mi)
