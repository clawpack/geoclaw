#!/usr/bin/env python
# encoding: utf-8
"""``TopoFile.read_header(apply_settings=True)`` and the KML boxes built on it
(follow-up to clawpack/geoclaw#790).

The header with the settings applied must describe the same grid that
``TopoFile.read()`` loads, because ``kmltools.topo2kml`` draws its box from it
in place of reading the whole file.
"""

import types

import numpy as np
import pytest

from clawpack.geoclaw import dtopotools, kmltools, topotools

pytestmark = pytest.mark.python

FILE_X = (-100.0, -80.0)
FILE_Y = (20.0, 30.0)
DX = 0.125
SHIFT = dict(x_shift=360.0, y_shift=1.0)


def _write_topo(tmp_path, topo_type):
    x = np.arange(FILE_X[0], FILE_X[1] + DX / 2, DX)
    y = np.arange(FILE_Y[0], FILE_Y[1] + DX / 2, DX)
    X, Y = np.meshgrid(x, y)
    Z = -100.0 + 2.0 * (X - FILE_X[0]) + 3.0 * (Y - FILE_Y[0])
    if topo_type == 4:
        xr = pytest.importorskip("xarray")
        pytest.importorskip("netCDF4")
        path = tmp_path / "topo.nc"
        xr.Dataset(
            {"z": (("lat", "lon"), Z, {"units": "m"})},
            coords={
                "lon": ("lon", x, {"units": "degrees_east",
                                   "standard_name": "longitude"}),
                "lat": ("lat", y, {"units": "degrees_north",
                                   "standard_name": "latitude"}),
            }).to_netcdf(path)
        return path
    t = topotools.Topography()
    t.x, t.y, t.Z = x, y, Z
    path = tmp_path / f"topo.tt{topo_type}"
    t.write(str(path), topo_type=topo_type)
    return path


def _write_dtopo(tmp_path, dtopo_type):
    x = np.linspace(-99.0, -81.0, 37)
    y = np.linspace(21.0, 29.0, 17)
    X, Y = np.meshgrid(x, y)
    d = dtopotools.DTopography()
    d.x, d.y, d.X, d.Y = x, y, X, Y
    d.times = np.array([0.0, 1.0])
    d.dZ = np.array([0.0 * X, 0.1 * np.exp(-((X + 90) ** 2 + (Y - 25) ** 2))])
    path = tmp_path / f"dtopo.dtt{dtopo_type}"
    d.write(str(path), dtopo_type=dtopo_type)
    return path


# Crops are given in domain coordinates, so the shifted cases crop in the
# shifted frame.  Edges fall both on and between grid points.
SETTINGS = {
    "crop": dict(crop_extent=[-95.0, -90.0, 22.0, 25.0]),
    "crop_between_points": dict(crop_extent=[-94.93, -90.04, 22.06, 25.11]),
    "crop_coarsen_buffer_align": dict(crop_extent=[-95.0, -90.0, 22.0, 25.0],
                                      coarsen=2, buffer=1,
                                      align=[-94.875, 22.125]),
    "coarsen": dict(coarsen=3),
    "shift": dict(**SHIFT),
    "shift_crop": dict(crop_extent=[265.0, 270.0, 23.0, 26.0], **SHIFT),
    "shift_crop_coarsen_buffer": dict(crop_extent=[265.0, 270.0, 23.0, 26.0],
                                      coarsen=2, buffer=1, **SHIFT),
}


@pytest.mark.parametrize("name", list(SETTINGS))
@pytest.mark.parametrize("topo_type", [2, 3, 4])
def test_read_header_apply_settings_matches_read(tmp_path, topo_type, name):
    path = _write_topo(tmp_path, topo_type)
    entry = topotools.TopoFile(str(path), topo_type, **SETTINGS[name])
    want = entry.read()
    got = entry.read_header(apply_settings=True)
    assert got is not None
    assert len(got.x) == len(want.x) and len(got.y) == len(want.y)
    np.testing.assert_allclose(got.x, want.x, rtol=0, atol=1e-9)
    np.testing.assert_allclose(got.y, want.y, rtol=0, atol=1e-9)
    np.testing.assert_allclose(got.extent, want.extent, rtol=0, atol=1e-9)
    np.testing.assert_allclose(got.delta, want.delta, rtol=0, atol=1e-12)


@pytest.mark.parametrize("topo_type", [2, 3, 4])
def test_read_header_default_is_still_the_file(tmp_path, topo_type):
    path = _write_topo(tmp_path, topo_type)
    entry = topotools.TopoFile(str(path), topo_type,
                               crop_extent=[265.0, 270.0, 23.0, 26.0],
                               coarsen=2, **SHIFT)
    h = entry.read_header()
    np.testing.assert_allclose(h.extent, [*FILE_X, *FILE_Y], rtol=0,
                               atol=1e-9)


@pytest.mark.parametrize("apply_settings", [False, True])
@pytest.mark.parametrize("topo_type", [2, 3, 4])
def test_read_header_Z_raises(tmp_path, topo_type, apply_settings):
    """The header object has the grid but no Z; Z comes from TopoFile.read()."""
    path = _write_topo(tmp_path, topo_type)
    entry = topotools.TopoFile(str(path), topo_type,
                               crop_extent=[265.0, 270.0, 23.0, 26.0],
                               coarsen=2, **SHIFT)
    h = entry.read_header(apply_settings=apply_settings)
    x, y = h.x.copy(), h.y.copy()           # the grid is still there
    with pytest.raises(RuntimeError, match=r"topofile\.read\(\)"):
        h.Z
    # Accessing Z did not read the file or change the grid.
    assert h._Z is None
    np.testing.assert_array_equal(h.x, x)
    np.testing.assert_array_equal(h.y, y)
    t = entry.read()
    assert t.Z.shape == (len(t.y), len(t.x))


@pytest.mark.parametrize("name", ["X", "Y"])
@pytest.mark.parametrize("apply_settings", [False, True])
@pytest.mark.parametrize("topo_type", [2, 3, 4])
def test_read_header_XY_raise(tmp_path, topo_type, apply_settings, name):
    """X and Y would be 2-D arrays the size of Z (tens of GB for global
    GEBCO), so the header object refuses them and points to x and y."""
    path = _write_topo(tmp_path, topo_type)
    entry = topotools.TopoFile(str(path), topo_type,
                               crop_extent=[265.0, 270.0, 23.0, 26.0],
                               coarsen=2, **SHIFT)
    h = entry.read_header(apply_settings=apply_settings)
    with pytest.raises(RuntimeError, match=r"len\(topo\.y\), len\(topo\.x\)"):
        getattr(h, name)
    assert h._X is None and h._Y is None
    # The documented replacement, and read() still gives X and Y.
    t = entry.read()
    assert t.X.shape == (len(t.y), len(t.x))
    if apply_settings:
        assert (len(h.y), len(h.x)) == t.X.shape


@pytest.mark.parametrize("topo_type", [2, 3, 4])
def test_topography_read_header_Z_still_reads_the_file(tmp_path, topo_type):
    """Topography.read_header() (v5.14 API) keeps its lazy X, Y and Z."""
    path = _write_topo(tmp_path, topo_type)
    t = topotools.Topography(str(path), topo_type)
    t.read_header()
    assert t.X.shape == (len(t.y), len(t.x))
    assert t.Z.shape == (len(t.y), len(t.x))


# --------------------------------------------------------------------------
# kmltools: boxes come from the settings, and the v5.14 calls still work
# --------------------------------------------------------------------------

@pytest.fixture
def boxes(monkeypatch, tmp_path):
    """Run in tmp_path and record the extent of every box written."""
    monkeypatch.chdir(tmp_path)
    drawn = []
    real = kmltools.box2kml

    def spy(xy, *args, **kwargs):
        drawn.append([float(v) for v in xy])
        return real(xy, *args, **kwargs)

    monkeypatch.setattr(kmltools, "box2kml", spy)
    return drawn


def test_topo2kml_box_is_in_shifted_frame(tmp_path, boxes):
    path = _write_topo(tmp_path, 3)
    entry = topotools.TopoFile(str(path), 3,
                               crop_extent=[265.0, 270.0, 23.0, 26.0],
                               **SHIFT)
    kmltools.topo2kml(entry)
    np.testing.assert_allclose(boxes, [[265.0, 270.0, 23.0, 26.0]],
                               rtol=0, atol=1e-9)


def test_topo2kml_no_overlap_warns_instead_of_silently_skipping(tmp_path,
                                                                boxes):
    path = _write_topo(tmp_path, 3)
    entry = topotools.TopoFile(str(path), 3,
                               crop_extent=[10.0, 20.0, 23.0, 26.0])
    with pytest.warns(UserWarning, match="no kml box"):
        kmltools.topo2kml(entry)
    assert boxes == []


def test_topo2kml_v514_positional_call(tmp_path, boxes):
    """``topo2kml(path, topo_type)`` is the v5.14 API and is used by
    ``fgmax2kml`` for point_style 4."""
    path = _write_topo(tmp_path, 3)
    kmltools.topo2kml(str(path), 3, color='8888FF')
    np.testing.assert_allclose(boxes, [[*FILE_X, *FILE_Y]], rtol=0,
                               atol=1e-9)


def test_fgmax2kml_point_style_4(tmp_path, boxes):
    path = _write_topo(tmp_path, 3)
    fg = types.SimpleNamespace(fgno=1, point_style=4, xy_fname=str(path))
    rundata = types.SimpleNamespace(
        fgmax_data=types.SimpleNamespace(fgmax_grids=[fg]))
    kmltools.fgmax2kml(rundata)
    np.testing.assert_allclose(boxes, [[*FILE_X, *FILE_Y]], rtol=0,
                               atol=1e-9)


@pytest.mark.parametrize("dtopo_type", [1, 3])
def test_dtopo2kml_v514_call(tmp_path, boxes, dtopo_type):
    """Type 1 has no header; it worked in v5.14 by reading the file."""
    path = _write_dtopo(tmp_path, dtopo_type)
    kmltools.dtopo2kml(str(path), dtopo_type)
    np.testing.assert_allclose(boxes, [[-99.0, -81.0, 21.0, 29.0]],
                               rtol=0, atol=1e-9)


@pytest.mark.parametrize("dtopo_type", [1, 3])
def test_dtopo2kml_applies_dtopofile_shift(tmp_path, boxes, dtopo_type):
    path = _write_dtopo(tmp_path, dtopo_type)
    entry = dtopotools.DTopoFile(str(path), dtopo_type, **SHIFT)
    kmltools.dtopo2kml(entry)
    np.testing.assert_allclose(boxes, [[261.0, 279.0, 22.0, 30.0]],
                               rtol=0, atol=1e-9)
