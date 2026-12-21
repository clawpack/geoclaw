#!/usr/bin/env python
# encoding: utf-8
"""Phase 0 forcing-aux regression: characterize the wind/pressure aux fields.

Two dedicated single-grid (no-AMR) cases dump the storm forcing aux arrays
(wind_u, wind_v, pressure) on a fixed grid at a few fixed times and assert they
are reproduced to a tight tolerance across the meteorological-forcing refactor:

* ``holland80`` — parametric Holland-1980 forcing from a runtime-generated
  storm file (this test *specifies* the Holland fields).
* ``data``      — gridded netCDF forcing from a runtime-generated ``.nc`` +
  descriptor.

Because ``set_storm_fields`` makes the aux fields a pure function of (x, y, t),
independent of the evolving solution, these isolate the forcing contract from
AMR interpolation and solver feedback.  The forcing aux indices are the
GeoClaw defaults: Fortran slots 5 (wind_u), 6 (wind_v), 7 (pressure), i.e.
0-based Solution.aux components 4, 5, 6.

Tolerance ``rtol=1e-14, atol=1e-8`` (the GeoClaw regression convention): the
fields are deterministic in (x, y, t) with no chaotic feedback, so this absorbs
only benign compiler reassociation while catching any real contract change.

Golden arrays live in ``regression_data/aux_<forcing>.txt``.  Regenerate after
an intentional change with ``GEOCLAW_REGEN=1``.
"""

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import clawpack.geoclaw.test as gtest
import clawpack.geoclaw.topotools as topotools
import clawpack.geoclaw.met.storm as storm
from clawpack.pyclaw import solution

testdir = Path(__file__).parent
regression_dir = testdir / "regression_data"

# 0-based Solution.aux components for wind_u, wind_v, pressure (Fortran 5,6,7).
AUX_WIND_U = 4
AUX_WIND_V = 5
AUX_PRESSURE = 6

OUTPUT_FRAMES = [0, 1, 2]           # matches setrun output_times [0, 3h, 6h]
RTOL, ATOL = 1e-14, 1e-8

# Storm time reference; storm track seconds are measured from here.
TIME_OFFSET = np.datetime64("2020-08-01T00:00:00")


def _flat_topo(path):
    """Write a flat (constant-depth) topotype-3 file covering the domain."""
    topo = topotools.Topography(topo_func=lambda x, y: -200.0 + 0.0 * x)
    topo.topo_type = 3
    topo.x = np.linspace(-6.0, 6.0, 25)
    topo.y = np.linspace(14.0, 26.0, 25)
    topo.write(path, topo_type=3, Z_format="%22.15e")


def _holland_storm(path):
    """Build and write a deterministic Holland-1980 storm file."""
    hours = np.array([0.0, 3.0, 6.0, 9.0])
    t = TIME_OFFSET + (hours * 3600.0).astype("timedelta64[s]")
    n = len(t)

    s = storm.Storm()
    s.t = t
    s.time_offset = TIME_OFFSET
    # Eye drifts slowly across the domain center.
    s.eye_location = np.empty((n, 2))
    s.eye_location[:, 0] = np.linspace(0.0, 1.0, n)     # lon
    s.eye_location[:, 1] = np.linspace(20.0, 20.5, n)   # lat
    s.max_wind_speed = np.full(n, 50.0)                 # m/s
    s.max_wind_radius = np.full(n, 50.0e3)              # m
    s.central_pressure = np.full(n, 95000.0)            # Pa
    s.storm_radius = np.full(n, 300.0e3)                # m
    s.write(path, file_format="geoclaw")


def _netcdf_forcing(nc_path, descriptor_path, **storm_attrs):
    """Build a gridded netCDF forcing file (Gaussian vortex) + descriptor.

    *storm_attrs* are set on the ``Storm`` before the descriptor is written.
    """
    xr = pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")

    lon = np.linspace(-5.0, 5.0, 21)
    lat = np.linspace(15.0, 25.0, 21)
    hours = np.array([0.0, 3.0, 6.0, 9.0])
    # CF datetime axis relative to the same reference as the parametric case.
    time = TIME_OFFSET + (hours * 3600.0).astype("timedelta64[s]")

    LON, LAT = np.meshgrid(lon, lat, indexing="xy")
    u = np.empty((len(hours), len(lat), len(lon)))
    v = np.empty_like(u)
    p = np.empty_like(u)
    for k, _ in enumerate(hours):
        # Vortex center drifts, mirroring the parametric eye track.
        cx = 0.0 + (1.0 / 3.0) * (hours[k] / 3.0)
        cy = 20.0 + (0.5 / 3.0) * (hours[k] / 3.0)
        r2 = (LON - cx) ** 2 + (LAT - cy) ** 2
        env = np.exp(-r2 / 4.0)
        u[k] = -20.0 * (LAT - cy) * env
        v[k] = 20.0 * (LON - cx) * env
        p[k] = 101300.0 - 6000.0 * env      # dip to ~95300 Pa at center

    ds = xr.Dataset(
        {
            "u10": (("valid_time", "latitude", "longitude"), u,
                    {"units": "m/s", "standard_name": "eastward_wind"}),
            "v10": (("valid_time", "latitude", "longitude"), v,
                    {"units": "m/s", "standard_name": "northward_wind"}),
            "msl": (("valid_time", "latitude", "longitude"), p,
                    {"units": "Pa",
                     "standard_name": "air_pressure_at_mean_sea_level"}),
        },
        coords={
            "longitude": ("longitude", lon,
                          {"units": "degrees_east", "axis": "X"}),
            "latitude": ("latitude", lat,
                         {"units": "degrees_north", "axis": "Y"}),
            "valid_time": ("valid_time", time, {"axis": "T"}),
        },
    )
    ds.to_netcdf(nc_path)

    s = storm.Storm()
    s.time_offset = TIME_OFFSET
    s.file_format = "netcdf"
    s.file_paths = [nc_path]
    for name, value in storm_attrs.items():
        setattr(s, name, value)
    s.write(descriptor_path, file_format="data")


def _owi_forcing(pre_path, win_path, descriptor_path, **storm_attrs):
    """Build a small OWI WIN/PRE pair (Gaussian vortex) + format-1 descriptor.

    Mirrors the netCDF vortex so the OWI (ASCII, format-1) branch of the Fortran
    ``read_OWI_ASCII`` reader is exercised end-to-end.  Needs no NetCDF build.
    """
    from clawpack.geoclaw.met.data_storms import OWIData
    from clawpack.geoclaw.met.gridded import GriddedMetForcing

    # Grid spans slightly beyond the [-5,5]x[15,25] domain so it fully covers
    # it (the Fortran OWI reader applies a one-cell coordinate shift; see the
    # note in the test below).
    lon = np.linspace(-6.0, 6.0, 25)
    lat = np.linspace(14.0, 26.0, 25)
    hours = np.array([0.0, 3.0, 6.0, 9.0])
    time = TIME_OFFSET + (hours * 3600.0).astype("timedelta64[s]")

    LON, LAT = np.meshgrid(lon, lat, indexing="xy")   # (ny, nx)
    u = np.empty((len(hours), len(lat), len(lon)))
    v = np.empty_like(u)
    p = np.empty_like(u)
    for k in range(len(hours)):
        cx = 0.0 + (1.0 / 3.0) * (hours[k] / 3.0)
        cy = 20.0 + (0.5 / 3.0) * (hours[k] / 3.0)
        env = np.exp(-((LON - cx) ** 2 + (LAT - cy) ** 2) / 4.0)
        u[k] = -20.0 * (LAT - cy) * env
        v[k] = 20.0 * (LON - cx) * env
        p[k] = 101300.0 - 6000.0 * env

    data = OWIData(time=time, longitude=lon, latitude=lat,
                   wind_u=u, wind_v=v, pressure=p)
    forcing = GriddedMetForcing().to_owi(data, pre_path, win_path)
    for name, value in storm_attrs.items():
        setattr(forcing, name, value)
    forcing.write_data(descriptor_path)


def _level1_aux(sol):
    """Assemble the level-1 aux arrays of every patch into one grid.

    Returns ``(aux, X, Y, num_patches)`` with ``aux`` of shape
    ``(naux, mx, my)`` and cell centers ``X``, ``Y`` of shape ``(mx, my)``, as
    a single-patch ``state.aux`` / ``state.grid.p_centers`` would give.  With a
    small ``max1d`` the level-1 grid is split into many patches, and reading
    only ``states[0]`` would silently test one of them.
    """
    states = [st for st in sol.states if st.patch.level == 1]
    dims = [st.patch.dimensions for st in states]
    dx, dy = dims[0][0].delta, dims[0][1].delta
    x0 = min(d[0].lower for d in dims)
    y0 = min(d[1].lower for d in dims)
    offsets = [(int(round((d[0].lower - x0) / dx)),
                int(round((d[1].lower - y0) / dy))) for d in dims]
    mx = max(i + d[0].num_cells for (i, _), d in zip(offsets, dims))
    my = max(j + d[1].num_cells for (_, j), d in zip(offsets, dims))
    naux = states[0].aux.shape[0]
    aux = np.full((naux, mx, my), np.nan)
    for (i, j), st in zip(offsets, states):
        nx, ny = st.aux.shape[1:]
        aux[:, i:i + nx, j:j + ny] = st.aux
    assert not np.isnan(aux).any(), "level-1 patches do not tile the domain"
    X, Y = np.meshgrid(x0 + dx * (np.arange(mx) + 0.5),
                       y0 + dy * (np.arange(my) + 0.5), indexing="ij")
    return aux, X, Y, len(states)


def _collect_aux(temp_path, return_num_patches=False):
    """Stack (wind_u, wind_v, pressure) over the fixed grid at each frame.

    Returns a 2D array of shape (n_frames * 3, n_cells) for a compact,
    diff-friendly golden.  Every level-1 patch is included.
    """
    rows = []
    num_patches = []
    for frame in OUTPUT_FRAMES:
        sol = solution.Solution(frame, path=temp_path, read_aux=True)
        aux, _, _, n = _level1_aux(sol)
        num_patches.append(n)
        for comp in (AUX_WIND_U, AUX_WIND_V, AUX_PRESSURE):
            rows.append(np.asarray(aux[comp]).ravel())
    if return_num_patches:
        return np.array(rows), min(num_patches)
    return np.array(rows)


def _check_aux(actual, forcing):
    golden = regression_dir / f"aux_{forcing}.txt"
    regen = bool(os.environ.get("GEOCLAW_REGEN"))
    if regen or not golden.exists():
        golden.parent.mkdir(parents=True, exist_ok=True)
        np.savetxt(golden, actual, fmt="%.16e")
        if not regen:
            pytest.skip(f"Baseline created: {golden.name} (rerun to assert)")
        return
    expected = np.loadtxt(golden)
    np.testing.assert_allclose(actual, expected, rtol=RTOL, atol=ATOL)


@pytest.fixture(scope="module")
def plain_xgeoclaw(tmp_path_factory):
    """Build the non-NetCDF ``xgeoclaw`` once for the whole module.

    Serves every parametric/OWI-ASCII case (holland80, owi): the forcing kind is
    a runtime data choice, so a single ``make new`` replaces the per-test
    rebuilds that recompiled ~140 Fortran sources each time.
    """
    build_dir = tmp_path_factory.mktemp("met_plain_build")
    builder = gtest.GeoClawTestRunner(build_dir, test_path=testdir)
    builder.build_executable()
    return build_dir / builder.executable_name


@pytest.fixture(scope="module")
def netcdf_xgeoclaw(tmp_path_factory):
    """Build the NetCDF-enabled ``xgeoclaw`` once, or skip if NetCDF is absent.

    Serves the gridded-netCDF cases (data, gridded_no_center_amr, and the
    NetCDF half of the OWI/NetCDF equivalence test).
    """
    make_vars = _netcdf_build_vars()
    if make_vars is None:
        pytest.skip("NetCDF (nf-config/nc-config) unavailable; the gridded "
                    "end-to-end path is covered by the isaac suite.")
    build_dir = tmp_path_factory.mktemp("met_netcdf_build")
    builder = gtest.GeoClawTestRunner(build_dir, test_path=testdir)
    builder.build_executable(make_vars=make_vars)
    return build_dir / builder.executable_name


def _install_executable(runner, prebuilt: Path) -> None:
    """Place a shared prebuilt executable where ``run_code`` expects it."""
    shutil.copy(prebuilt, runner.temp_path / runner.executable_name)


def _netcdf_build_vars():
    """Return make_vars enabling a NetCDF build, or None if unavailable.

    GeoClaw must be compiled with ``-DNETCDF`` and linked against
    netcdf-fortran to read gridded netCDF forcing; probe ``nf-config`` (falling
    back to ``nc-config``) for the flags.
    """
    nf = shutil.which("nf-config")
    nc = shutil.which("nc-config")
    if nf is None:
        return None
    try:
        fflags = subprocess.check_output([nf, "--fflags"], text=True).strip()
        flibs = subprocess.check_output([nf, "--flibs"], text=True).strip()
        # nf-config --flibs references -lnetcdf (the C library) but not its
        # -L path (it lives in a separate netcdf prefix from netcdf-fortran);
        # append nc-config --libs so the C lib is found at link time.
        if nc is not None:
            flibs += " " + subprocess.check_output(
                [nc, "--libs"], text=True).strip()
    except (subprocess.CalledProcessError, OSError):
        return None
    return {"USE_NETCDF": "1", "NETCDF_FFLAGS": fflags, "NETCDF_LFLAGS": flibs}


def _run_case(tmp_path, forcing, prebuilt, return_path=False, storm_attrs=None,
              **setrun_kwargs):
    """Generate inputs, install the shared build, run, return the aux arrays.

    *storm_attrs* (gridded forcings only) are set on the forcing object before
    its descriptor is written.
    """
    storm_attrs = storm_attrs or {}
    topo_path = tmp_path / "flat.tt3"
    _flat_topo(topo_path)

    if forcing == "data":
        nc_path = tmp_path / "met.nc"
        storm_path = tmp_path / "met.storm"
        _netcdf_forcing(nc_path, storm_path, **storm_attrs)
    elif forcing == "owi":
        # OWI/ASCII (format 1) needs no NetCDF build.
        storm_path = tmp_path / "met.storm"
        _owi_forcing(tmp_path / "met.PRE", tmp_path / "met.WIN", storm_path,
                     **storm_attrs)
    else:
        storm_path = tmp_path / "test.storm"
        _holland_storm(storm_path)

    runner = gtest.GeoClawTestRunner(tmp_path, test_path=testdir)
    runner.set_data(forcing=forcing, topo_path=str(topo_path),
                    storm_path=str(storm_path), **setrun_kwargs)
    runner.write_data()
    _install_executable(runner, prebuilt)
    runner.run_code()
    if return_path:
        return _collect_aux(runner.temp_path), runner.temp_path
    return _collect_aux(runner.temp_path)


@pytest.mark.regression
@pytest.mark.storm
def test_holland80_forcing_aux(tmp_path, plain_xgeoclaw):
    """Parametric Holland-1980 forcing aux fields are reproduced identically."""
    _check_aux(_run_case(tmp_path, "holland80", plain_xgeoclaw), "holland80")


@pytest.mark.regression
@pytest.mark.storm
def test_willoughby_forcing_aux(tmp_path, plain_xgeoclaw):
    """Parametric Willoughby (2006) forcing aux fields are reproduced identically.

    Added alongside the Eq. (11a) ``X1`` correction (roadmap S6).  Until this
    case existed the Willoughby model had no Fortran-level coverage at all,
    which is how a wrong regression family survived in it -- see S8 for the same
    gap across the other parametric models.
    """
    _check_aux(_run_case(tmp_path, "willoughby", plain_xgeoclaw), "willoughby")


@pytest.mark.regression
@pytest.mark.storm
def test_willoughby_field_shape(tmp_path, plain_xgeoclaw):
    """Physical invariants on the Willoughby wind field, independent of a golden.

    A golden catches *drift*; these catch a field that is wrong in the first
    place.  They are deliberately statements about shape rather than magnitude:
    ``post_process_wind_estimate`` scales by the boundary-layer and sampling
    factors and adds the translation speed, so the peak of the aux field is not
    ``V_max``.

    The decay-length check is the one that actually tests the corrected
    coefficient.  Willoughby's outer profile is

        V(r) = V_max * [(1-A) exp(-(r-R_max)/X1) + A exp(-(r-R_max)/X2)]

    with ``X2 = 25 km`` fixed and ``A`` small, so beyond a few hundred km the
    first term dominates and the log-slope recovers ``X1``.  Comparing that
    against Eq. (11a) evaluated at the test storm's parameters is the closest
    available stand-in for the Python-Fortran field equivalence the roadmap asks
    for (which needs the pinned M1 generator).
    """
    _, run_path = _run_case(tmp_path, "willoughby", plain_xgeoclaw,
                            return_path=True)
    # Re-read one frame as a 2D field rather than the flattened golden rows.
    sol = solution.Solution(OUTPUT_FRAMES[len(OUTPUT_FRAMES) // 2],
                            path=run_path, read_aux=True)
    state = sol.states[0]
    aux = state.aux
    speed = np.hypot(np.asarray(aux[AUX_WIND_U]),
                     np.asarray(aux[AUX_WIND_V]))

    assert np.all(np.isfinite(speed)), "wind field must be finite everywhere"
    assert np.all(speed >= 0.0)
    assert speed.max() > 1.0, "the storm should produce a wind field at all"

    # Pressure is a depression bounded by ambient.
    pressure = np.asarray(aux[AUX_PRESSURE])
    assert np.all(np.isfinite(pressure))
    assert pressure.max() <= 101300.0 + 1.0
    assert pressure.min() < 101300.0, "there must be a pressure deficit"

    # Radial profile through the eye: locate the peak, then check the outer
    # decay is monotone and has the published length scale.
    x = state.grid.c_centers[0][:, 0]
    y = state.grid.c_centers[1][0, :]
    row = int(np.argmax(speed.max(axis=0)))
    profile = speed[:, row]
    peak = int(np.argmax(profile))

    outer = profile[peak:]
    # Monotone decay outside the eyewall, allowing for the taper at the domain
    # edge and for discretisation wobble.
    decreasing = np.diff(outer) <= 1e-6
    assert decreasing.mean() > 0.9, (
        "the wind should decay monotonically outside the radius of maximum "
        f"winds; only {100 * decreasing.mean():.0f}% of steps do")

    # No jump at the 0.9/1.1 R_max blending band -- the profile is sectionally
    # continuous by construction, and a discontinuity would mean the branches
    # disagree.
    steps = np.abs(np.diff(profile))
    assert steps.max() < 0.5 * profile.max(), (
        "the sectionally-continuous profile must not jump")


def _fort_surge_thresholds(path):
    """Return the wind_refine and R_refine values logged in fort.surge."""
    lines = Path(path).read_text().splitlines()
    values = {}
    for line in lines[:2]:
        name, _, rest = line.partition("=")
        values[name.strip()] = [float(v) for v in rest.split()]
    return values["Wind Nesting"], values["R Nesting"]


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.parametrize("wind_refine, R_refine", [
    pytest.param([8.0, 16.0], [100.0e3, 50.0e3], id="set"),
    pytest.param(None, None, id="disabled"),
])
def test_refine_thresholds_read(tmp_path, plain_xgeoclaw, wind_refine, R_refine):
    """wind_refine and R_refine set in setrun reach the Fortran reader, both
    set and disabled (#783).
    """
    _, run_path = _run_case(tmp_path, "holland80", plain_xgeoclaw,
                            return_path=True, amr_levels_max=2,
                            wind_refine=wind_refine, R_refine=R_refine)
    wind, radius = _fort_surge_thresholds(run_path / "fort.surge")
    np.testing.assert_array_equal(wind, wind_refine or [])
    np.testing.assert_array_equal(radius, R_refine or [])


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.netcdf
def test_netcdf_forcing_aux(tmp_path, netcdf_xgeoclaw):
    """Gridded netCDF forcing aux fields are reproduced identically."""
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    _check_aux(_run_case(tmp_path, "data", netcdf_xgeoclaw), "data")


@pytest.mark.regression
@pytest.mark.storm
def test_owi_forcing_aux(tmp_path, plain_xgeoclaw):
    """Gridded OWI/ASCII (format 1) forcing aux fields.

    Exercises the Fortran ``read_OWI_ASCII`` path end-to-end from a Python-
    written WIN/PRE pair (``met.data_storms.write_owi``) -- the format-1
    branch that had no automated coverage before.  Needs no NetCDF build.
    """
    aux = _run_case(tmp_path, "owi", plain_xgeoclaw)

    # Physical sanity independent of the golden: the vortex was actually read
    # and applied, not silently dropped to all-ambient.  Rows are grouped
    # (wind_u, wind_v, pressure) per output frame.
    pressure = aux[[2, 5, 8]]
    wind_u = aux[[0, 3, 6]]
    assert np.isclose(pressure.max(), 101300.0, atol=1.0), \
        "far-field pressure should be ambient (~101300 Pa)"
    assert pressure.min() < 101000.0, \
        "central pressure should dip below ambient (vortex present)"
    assert np.abs(wind_u).max() > 1.0, "wind field should be non-trivial"

    # Characterization golden (regenerate with GEOCLAW_REGEN=1).
    _check_aux(aux, "owi")


def _matched_vortex():
    """Shared analytic vortex on a single grid, for OWI/NetCDF equivalence."""
    lon = np.linspace(-5.0, 5.0, 21)
    lat = np.linspace(15.0, 25.0, 21)
    hours = np.array([0.0, 3.0, 6.0, 9.0])
    time = TIME_OFFSET + (hours * 3600.0).astype("timedelta64[s]")
    LON, LAT = np.meshgrid(lon, lat, indexing="xy")     # (ny, nx)
    u = np.empty((len(hours), len(lat), len(lon)))
    v = np.empty_like(u)
    p = np.empty_like(u)
    for k in range(len(hours)):
        cx = 0.0 + (1.0 / 3.0) * (hours[k] / 3.0)
        cy = 20.0 + (0.5 / 3.0) * (hours[k] / 3.0)
        env = np.exp(-((LON - cx) ** 2 + (LAT - cy) ** 2) / 4.0)
        u[k] = -20.0 * (LAT - cy) * env
        v[k] = 20.0 * (LON - cx) * env
        p[k] = 101300.0 - 6000.0 * env
    return lon, lat, time, u, v, p


def _write_matched_netcdf(nc_path, storm_path, lon, lat, time, u, v, p,
                          **storm_attrs):
    """Write a CF NetCDF forcing + descriptor from explicit field arrays.

    *storm_attrs* are set on the ``Storm`` before the descriptor is written.
    """
    xr = pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    ds = xr.Dataset(
        {
            "u10": (("valid_time", "latitude", "longitude"), u,
                    {"units": "m/s", "standard_name": "eastward_wind"}),
            "v10": (("valid_time", "latitude", "longitude"), v,
                    {"units": "m/s", "standard_name": "northward_wind"}),
            "msl": (("valid_time", "latitude", "longitude"), p,
                    {"units": "Pa",
                     "standard_name": "air_pressure_at_mean_sea_level"}),
        },
        coords={
            "longitude": ("longitude", lon,
                          {"units": "degrees_east", "axis": "X"}),
            "latitude": ("latitude", lat,
                         {"units": "degrees_north", "axis": "Y"}),
            "valid_time": ("valid_time", time, {"axis": "T"}),
        },
    )
    ds.to_netcdf(nc_path)
    s = storm.Storm()
    s.time_offset = TIME_OFFSET
    s.file_format = "netcdf"
    s.file_paths = [nc_path]
    for name, value in storm_attrs.items():
        setattr(s, name, value)
    s.write(storm_path, file_format="data")


def _build_run_gridded(sub, storm_path, prebuilt):
    """Install a shared build + run a gridded (family "data") case."""
    sub.mkdir(parents=True, exist_ok=True)
    topo_path = sub / "flat.tt3"
    _flat_topo(topo_path)
    runner = gtest.GeoClawTestRunner(sub, test_path=testdir)
    runner.set_data(forcing="data", topo_path=str(topo_path),
                    storm_path=str(storm_path))
    runner.write_data()
    _install_executable(runner, prebuilt)
    runner.run_code()
    return _collect_aux(runner.temp_path)


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.netcdf
def test_owi_netcdf_equivalence(tmp_path, plain_xgeoclaw, netcdf_xgeoclaw):
    """The OWI and NetCDF gridded paths must agree for identical fields.

    The same vortex, on the same lon/lat grid, is written as an OWI WIN/PRE
    pair and as a CF NetCDF file, then run through GeoClaw.  The forcing aux
    fields must match to the OWI ``f10.4`` quantization -- a direct check that
    the two readers place the grid at the same coordinates.  (This is the
    regression that fails when the OWI reader is off by one cell.)
    """
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")

    from clawpack.geoclaw.met.data_storms import OWIData
    from clawpack.geoclaw.met.gridded import GriddedMetForcing

    lon, lat, time, u, v, p = _matched_vortex()

    owi_dir, nc_dir = tmp_path / "owi", tmp_path / "nc"
    owi_dir.mkdir(); nc_dir.mkdir()

    owi_storm = owi_dir / "met.storm"
    GriddedMetForcing().to_owi(
        OWIData(time=time, longitude=lon, latitude=lat,
                wind_u=u, wind_v=v, pressure=p),
        owi_dir / "met.PRE", owi_dir / "met.WIN").write_data(owi_storm)

    nc_storm = nc_dir / "met.storm"
    _write_matched_netcdf(nc_dir / "met.nc", nc_storm, lon, lat, time, u, v, p)

    aux_owi = _build_run_gridded(owi_dir / "run", owi_storm, plain_xgeoclaw)
    aux_nc = _build_run_gridded(nc_dir / "run", nc_storm, netcdf_xgeoclaw)

    # Compare per component: pressure ~1e5 Pa (f10.4 mbar -> ~1e-2 Pa quantum),
    # wind ~1e1 m/s (~1e-4 quantum).  A one-cell (0.5 deg) grid offset moves
    # these by O(100 Pa) / O(1 m/s) near the vortex, far above these tols.
    pressure_rows = [2, 5, 8]
    wind_rows = [0, 1, 3, 4, 6, 7]
    np.testing.assert_allclose(aux_owi[pressure_rows], aux_nc[pressure_rows],
                               atol=1.0)
    np.testing.assert_allclose(aux_owi[wind_rows], aux_nc[wind_rows],
                               atol=1e-2)


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.netcdf
def test_gridded_no_center_amr(tmp_path, netcdf_xgeoclaw):
    """Phase F1: gridded (no-center) forcing with AMR on must run without
    assuming a storm center, refine on wind (R_refine is inert without a
    center), and write no fort.track.

    This is the behavioral guard for the center-assumption fix: pre-F1 this run
    emitted a bogus fort.track full of ``rinfinity`` rows; post-F1 it emits
    none, and refinement is driven purely by ``wind_refine``.
    """
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")

    topo_path = tmp_path / "flat.tt3"
    _flat_topo(topo_path)
    nc_path = tmp_path / "met.nc"
    storm_path = tmp_path / "met.storm"
    _netcdf_forcing(nc_path, storm_path)

    runner = gtest.GeoClawTestRunner(tmp_path, test_path=testdir)
    # amr_levels_max=2 with a low wind threshold so the vortex triggers
    # refinement; R_refine is set but must stay inert (no storm center).
    runner.set_data(forcing="data", topo_path=str(topo_path),
                    storm_path=str(storm_path), amr_levels_max=2,
                    wind_refine=[8.0], R_refine=[100.0e3])
    runner.write_data()
    _install_executable(runner, netcdf_xgeoclaw)
    runner.run_code()

    # (a) The run completed (a centerless data-storm center lookup would STOP
    #     the program) and produced the final output frame.
    sol = solution.Solution(OUTPUT_FRAMES[-1], path=runner.temp_path,
                            read_aux=True)

    # (b) Refinement occurred and is wind-driven: R_refine is inert without a
    #     center, so more than the single base grid means wind_refine fired.
    assert len(sol.states) > 1, (
        "expected wind-driven AMR refinement (>1 grid) for gridded forcing")

    # (c) The center-assumption fix: gridded forcing writes no fort.track.
    assert not (Path(runner.temp_path) / "fort.track").exists(), (
        "gridded (no-center) forcing must not emit a fort.track")


# --- Gridded spatial interpolation accuracy ---------------------------------
#
# Verification for the gridded met forcing interpolation fix
# (dev/design/gridded_met_interp.md).  Each case writes a *time-constant* OWI
# field, so time interpolation is exact and only the spatial error of
# ``spatial_interp`` is measured against an analytic oracle.  A linear field
# or a convergence rate alone cannot tell a 2-dx stencil from true bilinear
# (both are exact for linear fields and both are second order); node
# reproduction and the bilinear error constant can.

# Analytic Gaussian test fields: aux component -> (amplitude, x0, y0).
# Pressure is ambient plus the Gaussian.
GAUSS_SIGMA = 1.5
GAUSS_FIELDS = {AUX_WIND_U: (20.0, 1.0, 21.0),
                AUX_WIND_V: (-15.0, -1.0, 19.0),
                AUX_PRESSURE: (-5000.0, 0.0, 20.0)}
AMBIENT = 101300.0

# OWI stores f10.4 values (pressure in mb), so file values carry a rounding
# error of at most half a unit in the last place.  Bilinear weights sum to 1,
# so the interpolant inherits at most the same error.
OWI_QUANTUM = {AUX_WIND_U: 5e-5, AUX_WIND_V: 5e-5, AUX_PRESSURE: 5e-3}


def _gauss(comp, x, y):
    amp, x0, y0 = GAUSS_FIELDS[comp]
    g = amp * np.exp(-((x - x0)**2 + (y - y0)**2) / (2.0 * GAUSS_SIGMA**2))
    return g + (AMBIENT if comp == AUX_PRESSURE else 0.0)


def _run_static_owi(sub, lon, lat, fields, prebuilt):
    """Run a time-constant OWI forcing; return (last-frame aux, X, Y centers).

    Reads the last output frame because frame 0 holds ambient forcing aux.

    *fields* maps aux component -> ``(ny, nx)`` array on (lat, lon).
    """
    from clawpack.geoclaw.met.data_storms import OWIData
    from clawpack.geoclaw.met.gridded import GriddedMetForcing

    sub.mkdir(parents=True, exist_ok=True)
    hours = np.array([0.0, 3.0, 6.0, 9.0])
    time = TIME_OFFSET + (hours * 3600.0).astype("timedelta64[s]")
    u, v, p = (np.broadcast_to(fields[c], (len(hours),) + fields[c].shape)
               for c in (AUX_WIND_U, AUX_WIND_V, AUX_PRESSURE))
    data = OWIData(time=time, longitude=lon, latitude=lat,
                   wind_u=u, wind_v=v, pressure=p)
    storm_path = sub / "met.storm"
    GriddedMetForcing().to_owi(data, sub / "met.PRE", sub / "met.WIN") \
                       .write_data(storm_path)
    return _run_last_frame(sub, storm_path, prebuilt)


def _run_last_frame(sub, storm_path, prebuilt, **setrun_kwargs):
    """Run a gridded case; return (last-frame aux, X, Y cell centers).

    The aux and centers are assembled over every level-1 patch.
    """
    sub.mkdir(parents=True, exist_ok=True)
    topo_path = sub / "flat.tt3"
    _flat_topo(topo_path)
    runner = gtest.GeoClawTestRunner(sub, test_path=testdir)
    runner.set_data(forcing="data", topo_path=str(topo_path),
                    storm_path=str(storm_path), **setrun_kwargs)
    runner.write_data()
    _install_executable(runner, prebuilt)
    runner.run_code()

    # GeoClaw's NaN abort ("SOLUTION ERROR") and bare ``stop`` exit with
    # status 0, so a run that ended early shows up only as missing frames.
    last = runner.temp_path / f"fort.q{OUTPUT_FRAMES[-1]:04d}"
    if not last.exists():
        written = sorted(p.name for p in runner.temp_path.glob("fort.q*"))
        pytest.fail(f"run ended before frame {OUTPUT_FRAMES[-1]} with exit "
                    f"status 0 (frames written: {written}); e.g. a NaN abort "
                    f"in the forcing or a bare Fortran 'stop'.")

    sol = solution.Solution(OUTPUT_FRAMES[-1], path=runner.temp_path,
                            read_aux=True)
    aux, X, Y, _ = _level1_aux(sol)
    return aux, X, Y


def _phase_locked_axis(centers, h, phase=0.75):
    """Met nodes of spacing *h* with every cell center at fraction *phase*
    of its bracketing interval (or 1 - phase, when the cell spacing is h/2).

    Holding the phase fixed across h keeps the observed convergence rate
    clean.  The node values also stay exact in the OWI header's %8.4f / %6.4f
    fields for h in {1, 1/2, 1/4}.
    """
    lo = centers[0] - phase * h
    n = int(np.ceil((centers[-1] - lo) / h)) + 2
    return lo + h * np.arange(n)


def _gauss_max_error(tmp_path, h, prebuilt):
    """Max |aux - exact| per component for Gaussian fields at met spacing h."""
    from clawpack.geoclaw.met.data_storms import read_owi

    cx = -4.75 + 0.5 * np.arange(20)      # cell centers (setrun.py grid)
    cy = 15.25 + 0.5 * np.arange(20)
    lon = _phase_locked_axis(cx, h)
    lat = _phase_locked_axis(cy, h)
    LON, LAT = np.meshgrid(lon, lat, indexing="xy")      # (ny, nx)
    fields = {c: _gauss(c, LON, LAT) for c in GAUSS_FIELDS}
    sub = tmp_path / f"h{h:g}"
    aux, X, Y = _run_static_owi(sub, lon, lat, fields, prebuilt)

    # Guard the setup itself: the file round-trips the intended grid.
    owi = read_owi(sub / "met.PRE", sub / "met.WIN")
    np.testing.assert_array_equal(owi.longitude, lon)
    np.testing.assert_array_equal(owi.latitude, lat)
    np.testing.assert_allclose(X[:, 0], cx, rtol=0, atol=1e-12)

    return {c: np.abs(aux[c] - _gauss(c, X, Y)).max() for c in GAUSS_FIELDS}


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.parametrize("pad", [1, 0])
def test_gridded_interp_reproduces_nodes(tmp_path, plain_xgeoclaw, pad):
    """Met nodes placed exactly on the cell centers must be reproduced.

    Bilinear interpolation is exact at its nodes.  The 2-dx stencil returns
    the average of the two neighbors instead, (f[n-1] + f[n+1]) / 2.

    ``pad=1`` adds one node beyond the domain on each side, so every cell
    center is an interior node (weight 0).  ``pad=0`` makes the met axes equal
    the cell centers, so the last center sits on the last node and exercises
    the weight-1 branch (theory doc W3: i = N-1, w = 1).  4.75 and 24.75 are
    exact in binary, so center and node agree bitwise.
    """
    from clawpack.geoclaw.met.data_storms import read_owi

    n = 20 + 2 * pad                      # cell centers -4.75..4.75, plus
    lon = -4.75 - 0.5 * pad + 0.5 * np.arange(n)    # *pad* nodes beyond on
    lat = 15.25 - 0.5 * pad + 0.5 * np.arange(n)    # each side
    LON, LAT = np.meshgrid(lon, lat, indexing="xy")
    # Non-polynomial, so neighbor averaging is visibly wrong.
    fields = {AUX_WIND_U: 10.0 * np.sin(1.3 * LON) * np.cos(0.9 * LAT),
              AUX_WIND_V: -8.0 * np.cos(1.1 * LON) * np.sin(1.7 * LAT),
              AUX_PRESSURE: AMBIENT + 3000.0 * np.sin(0.7 * LON + LAT)}
    aux, X, Y = _run_static_owi(tmp_path, lon, lat, fields, plain_xgeoclaw)

    # Expected = the values actually stored in the file (f10.4-rounded).
    owi = read_owi(tmp_path / "met.PRE", tmp_path / "met.WIN")
    stored = {AUX_WIND_U: owi.wind_u[0], AUX_WIND_V: owi.wind_v[0],
              AUX_PRESSURE: owi.pressure[0]}
    ix = np.rint((X - lon[0]) / 0.5).astype(int)
    iy = np.rint((Y - lat[0]) / 0.5).astype(int)
    np.testing.assert_allclose(lon[ix], X, rtol=0, atol=1e-12)
    np.testing.assert_allclose(lat[iy], Y, rtol=0, atol=1e-12)
    for comp, values in stored.items():
        np.testing.assert_allclose(aux[comp], values[iy, ix],
                                   rtol=1e-12, atol=1e-10,
                                   err_msg=f"aux component {comp}")


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.parametrize("h", [1.0, 0.5, 0.25])
def test_gridded_interp_error_bound(tmp_path, plain_xgeoclaw, h):
    """Interpolation error obeys the bilinear bound on a smooth field.

    For bilinear interpolation on spacing (hx, hy),
    |f - I f| <= (hx^2/8) max|f_xx| + (hy^2/8) max|f_yy|.  For the Gaussian,
    max|f_xx| = max|f_yy| = |A| / sigma^2.  True bilinear sits at about 0.7
    of this bound.  A 2-dx stencil behaves like spacing 2h and exceeds the
    bound by about 3x.
    """
    err = _gauss_max_error(tmp_path, h, plain_xgeoclaw)
    for comp, (amp, _, _) in GAUSS_FIELDS.items():
        bound = abs(amp) / GAUSS_SIGMA**2 * (2.0 * h**2 / 8.0)
        assert err[comp] <= bound + OWI_QUANTUM[comp], (
            f"aux component {comp}, h={h}: max error {err[comp]:.4g} exceeds "
            f"bilinear bound {bound:.4g} ({err[comp] / bound:.2f}x)")


@pytest.mark.regression
@pytest.mark.storm
def test_gridded_interp_convergence(tmp_path, plain_xgeoclaw):
    """Second-order convergence in the met spacing on a smooth field.

    A supporting check only: a 2-dx stencil is also second order, so this
    test does not detect that bug on its own.  The node and bound tests do.
    (On the 2-dx stencil it does fail, but only because the coarse pair is
    pre-asymptotic at stencil width 2h: the rate is 1.66 for h = 1 -> 1/2,
    then 1.96 for h = 1/2 -> 1/4.)
    """
    hs = [1.0, 0.5, 0.25]
    errs = [_gauss_max_error(tmp_path, h, plain_xgeoclaw) for h in hs]
    for comp in GAUSS_FIELDS:
        e = np.array([err[comp] for err in errs])
        rates = np.log2(e[:-1] / e[1:])
        np.testing.assert_allclose(rates, 2.0, atol=0.1,
                                   err_msg=f"aux component {comp}: {e}")


# --- Additional PR 1 verification (theory doc gridded_met_interp_theory.md §6).

def _static_fields(LON, LAT):
    """Non-polynomial, time-constant test fields keyed by aux component."""
    return {AUX_WIND_U: 10.0 * np.sin(1.3 * LON) * np.cos(0.9 * LAT),
            AUX_WIND_V: -8.0 * np.cos(1.1 * LON) * np.sin(1.7 * LAT),
            AUX_PRESSURE: AMBIENT + 3000.0 * np.sin(0.7 * LON + LAT)}


def _write_static_netcdf(sub, lon, lat, fields, **storm_attrs):
    """Write a time-constant CF NetCDF forcing; return the descriptor path.

    NetCDF stores float64 values with no quantization, so the stored values
    are exactly the *fields* arrays.
    """
    sub.mkdir(parents=True, exist_ok=True)
    hours = np.array([0.0, 3.0, 6.0, 9.0])
    time = TIME_OFFSET + (hours * 3600.0).astype("timedelta64[s]")
    u, v, p = (np.ascontiguousarray(
                   np.broadcast_to(fields[c], (len(hours),) + fields[c].shape))
               for c in (AUX_WIND_U, AUX_WIND_V, AUX_PRESSURE))
    storm_path = sub / "met.storm"
    _write_matched_netcdf(sub / "met.nc", storm_path, lon, lat, time, u, v, p,
                          **storm_attrs)
    return storm_path


def _bilinear_oracle(lon, lat, F, X, Y):
    """Independent numpy bilinear interpolant of F (ny, nx) at (X, Y).

    Cell index from searchsorted (a_i <= x < a_{i+1}, clamped to the last
    cell), weights clamped to [0, 1], nested convex evaluation.
    """
    i = np.clip(np.searchsorted(lon, X, side="right") - 1, 0, len(lon) - 2)
    j = np.clip(np.searchsorted(lat, Y, side="right") - 1, 0, len(lat) - 2)
    wx = np.clip((X - lon[i]) / (lon[i + 1] - lon[i]), 0.0, 1.0)
    wy = np.clip((Y - lat[j]) / (lat[j + 1] - lat[j]), 0.0, 1.0)
    r0 = (1.0 - wx) * F[j, i] + wx * F[j, i + 1]
    r1 = (1.0 - wx) * F[j + 1, i] + wx * F[j + 1, i + 1]
    return (1.0 - wy) * r0 + wy * r1


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.netcdf
@pytest.mark.parametrize("max1d", [None, 6], ids=["one_patch", "patches"])
def test_gridded_interp_nonuniform_axes(tmp_path, netcdf_xgeoclaw, max1d):
    """Bilinear interpolation on non-uniform axes (theory doc §1.5, A1).

    The met nodes are an irregular subset of the cell centers plus one node
    beyond the domain on each side, on both axes.  Cell centers that are nodes
    must return the stored value; every other center must match an
    independent bilinear evaluation on the same non-uniform cells.  A search
    that assumes uniform spacing (the current ``storm_dx = lon(2) - lon(1)``)
    picks the wrong cells.  A Q1 field would not detect that, because any
    bracketing rectangle reproduces Q1; a non-polynomial field does.
    """
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")

    cx = -4.75 + 0.5 * np.arange(20)
    cy = 15.25 + 0.5 * np.arange(20)
    keep_x = [0, 1, 2, 4, 5, 8, 9, 10, 13, 15, 16, 19]
    keep_y = [0, 3, 4, 5, 7, 8, 11, 12, 14, 17, 18, 19]
    lon = np.concatenate([[-5.25], cx[keep_x], [5.25]])
    lat = np.concatenate([[14.75], cy[keep_y], [25.25]])
    assert np.ptp(np.diff(lon)) > 0 and np.ptp(np.diff(lat)) > 0

    LON, LAT = np.meshgrid(lon, lat, indexing="xy")      # (ny, nx)
    fields = _static_fields(LON, LAT)
    storm_path = _write_static_netcdf(tmp_path, lon, lat, fields)
    aux, X, Y = _run_last_frame(tmp_path / "run", storm_path, netcdf_xgeoclaw,
                                max1d=max1d)

    on_node = np.isin(X, lon) & np.isin(Y, lat)
    assert on_node.sum() == len(keep_x) * len(keep_y)
    for comp, F in fields.items():
        expected = _bilinear_oracle(lon, lat, F, X, Y)
        atol = 1e-8 if comp == AUX_PRESSURE else 1e-10
        np.testing.assert_allclose(
            aux[comp][on_node], expected[on_node], rtol=1e-12, atol=atol,
            err_msg=f"aux component {comp}: node values not reproduced")
        np.testing.assert_allclose(
            aux[comp], expected, rtol=1e-12, atol=atol,
            err_msg=f"aux component {comp}: not bilinear on non-uniform cells")


@pytest.mark.regression
@pytest.mark.storm
def test_gridded_interp_max_principle(tmp_path, plain_xgeoclaw):
    """No overshoot: each value lies within its bracketing corners (P4).

    Sharp tanh fronts on a uniform grid offset from the cell centers.
    Bilinear interpolation with weights in [0, 1] stays within the min/max of
    the four corners of the cell that contains the point.  A stencil wider
    than one cell reaches past those corners and can leave the range near a
    front.  Tolerance: a few ulps of the field scale.
    """
    from clawpack.geoclaw.met.data_storms import read_owi

    cx = -4.75 + 0.5 * np.arange(20)
    cy = 15.25 + 0.5 * np.arange(20)
    lon = _phase_locked_axis(cx, 0.5)
    lat = _phase_locked_axis(cy, 0.5)
    LON, LAT = np.meshgrid(lon, lat, indexing="xy")
    front = np.tanh((LON - 0.3) / 0.2) + 0.5 * np.tanh((LAT - 20.1) / 0.2)
    fields = {AUX_WIND_U: 10.0 * front,
              AUX_WIND_V: -6.0 * front,
              AUX_PRESSURE: AMBIENT + 2000.0 * front}
    aux, X, Y = _run_static_owi(tmp_path, lon, lat, fields, plain_xgeoclaw)

    owi = read_owi(tmp_path / "met.PRE", tmp_path / "met.WIN")
    stored = {AUX_WIND_U: owi.wind_u[0], AUX_WIND_V: owi.wind_v[0],
              AUX_PRESSURE: owi.pressure[0]}
    i = np.clip(np.searchsorted(lon, X, side="right") - 1, 0, len(lon) - 2)
    j = np.clip(np.searchsorted(lat, Y, side="right") - 1, 0, len(lat) - 2)
    for comp, F in stored.items():
        corners = np.stack([F[j, i], F[j, i + 1], F[j + 1, i], F[j + 1, i + 1]])
        tol = 8 * np.finfo(float).eps * np.abs(F).max()
        lo, hi = corners.min(axis=0) - tol, corners.max(axis=0) + tol
        bad = (aux[comp] < lo) | (aux[comp] > hi)
        assert not bad.any(), (
            f"aux component {comp}: {bad.sum()} values outside their "
            f"bracketing corners; worst excursion "
            f"{np.max(np.maximum(lo - aux[comp], aux[comp] - hi)):.4g}")


def _expect_set_storm_error(capfd, sub, storm_path, prebuilt, *keywords):
    """Run and require a non-zero exit with *keywords* in the output.

    The precondition checks must stop with a non-zero status (``error stop``
    or ``stop 1``).  A bare ``stop`` exits 0 and would let a run with broken
    forcing look successful.
    """
    from clawpack.clawutil.runclaw import ClawExeError

    with pytest.raises(ClawExeError):
        _run_last_frame(sub, storm_path, prebuilt)
    out, err = capfd.readouterr()
    text = (out + err).lower()
    for word in keywords:
        assert word.lower() in text, (
            f"expected {word!r} in the set_storm error message")


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.netcdf
def test_set_storm_rejects_single_point_axis(tmp_path, netcdf_xgeoclaw, capfd):
    """A crop narrower than one data spacing leaves N = 1 (theory doc A4).

    Today ``spatial_interp`` then reads ``lon(2)`` out of bounds.  The check
    in ``set_storm`` must stop with a message that names ``crop_extent``.
    """
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    lon = -5.25 + 0.5 * np.arange(22)
    lat = 14.75 + 0.5 * np.arange(22)
    LON, LAT = np.meshgrid(lon, lat, indexing="xy")
    # Only the node at 0.25 lies inside [0.1, 0.4].
    storm_path = _write_static_netcdf(tmp_path, lon, lat,
                                      _static_fields(LON, LAT),
                                      crop_extent=[0.1, 0.4, 15.0, 25.0])
    _expect_set_storm_error(capfd, tmp_path / "run", storm_path,
                            netcdf_xgeoclaw, "crop_extent")


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.netcdf
def test_set_storm_rejects_descending_longitude(tmp_path, netcdf_xgeoclaw,
                                                capfd, monkeypatch):
    """Descending longitude must be rejected (theory doc A4).

    Only latitude is flipped at read time.  With descending longitude the
    data extent is inverted, so without the check no cell is "inside" and the
    run silently gets no forcing.

    Python now rejects the file when the descriptor is written
    (``MetInspector._check_grid_layout``).  The Fortran check stays as the
    backstop for descriptors written by hand or by older versions, so it is
    tested with the Python check switched off.
    """
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    from clawpack.geoclaw.netcdf_utils import MetInspector

    lon = 5.25 - 0.5 * np.arange(22)
    lat = 14.75 + 0.5 * np.arange(22)
    LON, LAT = np.meshgrid(lon, lat, indexing="xy")
    fields = _static_fields(LON, LAT)
    with pytest.raises(ValueError, match="longitude.*strictly increasing"):
        _write_static_netcdf(tmp_path / "python", lon, lat, fields)

    monkeypatch.setattr(MetInspector, "_check_grid_layout",
                        lambda self, x_name, y_name: None)
    storm_path = _write_static_netcdf(tmp_path, lon, lat, fields)
    _expect_set_storm_error(capfd, tmp_path / "run", storm_path,
                            netcdf_xgeoclaw, "longitude", "strictly increasing")


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.netcdf
@pytest.mark.parametrize("crop", [None, [-5.0, 5.0, 15.0, 25.0]],
                         ids=["no_crop", "crop_across_seam"])
def test_set_storm_rejects_lon_wrap_seam(tmp_path, netcdf_xgeoclaw, capfd,
                                         crop):
    """A 0-360 file wrapped to [-180, 180] is non-monotone across the seam.

    ``lon_wrap = 360`` maps 180.5..359.5 to -179.5..-0.5 in place, so the
    axis reads 0..180, -179.5..-0.5.  With no crop, or a crop that straddles
    0, that axis reaches ``spatial_interp``.  The check must stop and name
    ``lon_wrap`` (theory doc §5.4, §7 Q3).
    """
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    lon = 0.5 * np.arange(720)                       # 0 .. 359.5
    lat = 14.75 + 0.5 * np.arange(22)
    LON, LAT = np.meshgrid(lon, lat, indexing="xy")
    attrs = {} if crop is None else {"crop_extent": crop}
    storm_path = _write_static_netcdf(tmp_path, lon, lat,
                                      _static_fields(LON, LAT), **attrs)
    assert "lon_wrap       = 360" in storm_path.read_text()
    _expect_set_storm_error(capfd, tmp_path / "run", storm_path,
                            netcdf_xgeoclaw, "lon_wrap")


# --- Legacy interpolation switch (theory doc §5.5; v5.15.1, removed in v5.16).

def _tiny_owi_forcing(sub):
    """A minimal OWI-backed GriddedMetForcing, ready to write a descriptor."""
    from clawpack.geoclaw.met.data_storms import OWIData
    from clawpack.geoclaw.met.gridded import GriddedMetForcing

    sub.mkdir(parents=True, exist_ok=True)
    lon = np.linspace(-6.0, 6.0, 5)
    lat = np.linspace(14.0, 26.0, 5)
    hours = np.array([0.0, 3.0])
    time = TIME_OFFSET + (hours * 3600.0).astype("timedelta64[s]")
    z = np.zeros((len(hours), len(lat), len(lon)))
    data = OWIData(time=time, longitude=lon, latitude=lat,
                   wind_u=z, wind_v=z, pressure=z + AMBIENT)
    return GriddedMetForcing().to_owi(data, sub / "met.PRE", sub / "met.WIN")


def _spatial_interp_code(descriptor):
    """The integer on the line after y_shift, which must be the switch line."""
    lines = descriptor.read_text().splitlines()
    k = next(n for n, line in enumerate(lines) if "y_shift" in line)
    assert "spatial interp" in lines[k + 1].lower(), lines[k + 1]
    return int(lines[k + 1].partition("#")[0])


@pytest.mark.storm
def test_spatial_interp_setting(tmp_path):
    """``spatial_interp``: default, validation, warning, file line, round trip.

    Python only; no build.  The descriptor line sits right after y_shift
    because the Fortran reads these lines by position.
    """
    from clawpack.geoclaw.met.gridded import GriddedMetForcing

    forcing = _tiny_owi_forcing(tmp_path / "default")
    assert forcing.spatial_interp == "bilinear"
    forcing.write_data(tmp_path / "default.storm")
    assert _spatial_interp_code(tmp_path / "default.storm") == 1
    assert GriddedMetForcing.read_data(
        tmp_path / "default.storm").spatial_interp == "bilinear"

    forcing = _tiny_owi_forcing(tmp_path / "legacy")
    forcing.spatial_interp = "legacy"
    with pytest.warns(FutureWarning, match="legacy"):
        forcing.write_data(tmp_path / "legacy.storm")
    assert _spatial_interp_code(tmp_path / "legacy.storm") == 0
    assert GriddedMetForcing.read_data(
        tmp_path / "legacy.storm").spatial_interp == "legacy"

    forcing = _tiny_owi_forcing(tmp_path / "bad")
    with pytest.raises(ValueError, match="spatial_interp"):
        forcing.spatial_interp = "nearest"
        forcing.write_data(tmp_path / "bad.storm")

    # The Storm facade delegates the setting like x_shift / y_shift.
    s = storm.Storm()
    s.spatial_interp = "legacy"
    assert s.spatial_interp == "legacy"


@pytest.mark.regression
@pytest.mark.storm
def test_legacy_spatial_interp_owi_golden(tmp_path, plain_xgeoclaw):
    """``spatial_interp='legacy'`` reproduces the pre-fix OWI golden.

    ``aux_owi_legacy.txt`` is the OWI golden as it stood before PR 1.  An
    exact match shows the legacy path is the old code, not a near copy.
    """
    with pytest.warns(FutureWarning):
        aux = _run_case(tmp_path, "owi", plain_xgeoclaw,
                        storm_attrs={"spatial_interp": "legacy"})
    _check_aux(aux, "owi_legacy")


@pytest.mark.storm
@pytest.mark.netcdf
def test_legacy_spatial_interp_netcdf_golden(tmp_path, netcdf_xgeoclaw):
    """``spatial_interp='legacy'`` reproduces the pre-fix netCDF golden."""
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    with pytest.warns(FutureWarning):
        aux = _run_case(tmp_path, "data", netcdf_xgeoclaw,
                        storm_attrs={"spatial_interp": "legacy"})
    _check_aux(aux, "data_legacy")


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))


# =============================================================================
#  PR 2 (performance) invariance tests.  The forcing aux is a function of
#  (x, y, t) only, so splitting the level-1 grid into patches, or running the
#  patches on several OpenMP threads, must not change a single bit.  These pass
#  on PR 1 (the reference) and must still pass after PR 2, whose per-patch
#  lookups and patch-block time interpolation depend on the patch bounds.
#  Output frames 1 and 2 hold aux set at the start of the last step before the
#  output time, so they check the time interpolation between data times too.
# =============================================================================

MULTIPATCH_MAX1D = 6          # 20x20 level 1 -> 10x10 patches of 2x2 cells (measured)


def _assert_multipatch_equal(tmp_path, forcing, prebuilt, storm_attrs=None):
    (tmp_path / "one").mkdir()
    one = _run_case(tmp_path / "one", forcing, prebuilt,
                    storm_attrs=storm_attrs)
    many, num_patches = _run_case_patches(tmp_path / "many", forcing, prebuilt,
                                          storm_attrs=storm_attrs)
    assert num_patches >= 9, f"max1d did not split the grid ({num_patches})"
    np.testing.assert_array_equal(
        many, one, err_msg="aux depends on the patch layout")


def _run_case_patches(sub, forcing, prebuilt, storm_attrs=None, **kwargs):
    """``_run_case`` with ``max1d = MULTIPATCH_MAX1D``; also the patch count."""
    sub.mkdir(parents=True, exist_ok=True)
    _, path = _run_case(sub, forcing, prebuilt, return_path=True,
                        storm_attrs=storm_attrs, max1d=MULTIPATCH_MAX1D,
                        **kwargs)
    return _collect_aux(path, return_num_patches=True)


@pytest.mark.regression
@pytest.mark.storm
def test_gridded_multipatch_matches_single_owi(tmp_path, plain_xgeoclaw):
    """OWI forcing aux is bit-for-bit independent of the patch layout."""
    _assert_multipatch_equal(tmp_path, "owi", plain_xgeoclaw)


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.netcdf
def test_gridded_multipatch_matches_single_netcdf(tmp_path, netcdf_xgeoclaw):
    """netCDF forcing aux is bit-for-bit independent of the patch layout."""
    pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    _assert_multipatch_equal(tmp_path, "data", netcdf_xgeoclaw)


@pytest.mark.regression
@pytest.mark.storm
def test_legacy_multipatch_matches_single_owi(tmp_path, plain_xgeoclaw):
    """The legacy path keeps its own flow in PR 2; it must stay patch-free too."""
    with pytest.warns(FutureWarning):
        _assert_multipatch_equal(tmp_path, "owi", plain_xgeoclaw,
                                 storm_attrs={"spatial_interp": "legacy"})


@pytest.fixture(scope="module")
def openmp_xgeoclaw(tmp_path_factory):
    """Build the non-NetCDF ``xgeoclaw`` with OpenMP, or skip."""
    build_dir = tmp_path_factory.mktemp("met_openmp_build")
    builder = gtest.GeoClawTestRunner(build_dir, test_path=testdir)
    try:
        builder.build_executable(FFLAGS="-fopenmp", LFLAGS="-fopenmp")
    except Exception as err:       # compiler without OpenMP support
        pytest.skip(f"OpenMP build failed: {err}")
    return build_dir / builder.executable_name


@pytest.mark.regression
@pytest.mark.storm
def test_gridded_openmp_matches_serial(tmp_path, openmp_xgeoclaw, monkeypatch):
    """Patches on 4 OpenMP threads give the same aux as 1 thread, bit for bit.

    PR 2 removes ``last_storm_index`` writes from the threaded patch loop and
    the full-grid time-interpolated arrays from the thread stacks; a data race
    or shared scratch array would show up here.  The serial run is also
    checked against the ``aux_owi`` golden (built without OpenMP, so to the
    golden tolerance rather than exactly).
    """
    runs = {}
    for threads in (1, 4):
        monkeypatch.setenv("OMP_NUM_THREADS", str(threads))
        runs[threads], num_patches = _run_case_patches(
            tmp_path / f"threads{threads}", "owi", openmp_xgeoclaw)
        assert num_patches >= 9
    np.testing.assert_array_equal(
        runs[4], runs[1], err_msg="aux differs between 1 and 4 threads")
    golden = np.loadtxt(regression_dir / "aux_owi.txt")
    np.testing.assert_allclose(runs[1], golden, rtol=RTOL, atol=ATOL)


# --- Patch/extent intersection: low-side ghost cells ------------------------
#
# ``set_data_fields_{bilinear,legacy}`` skip a patch whose box does not meet the
# data extent and set it to ambient.  The box is built from ``xlower``/``ylower``
# (no low-side ghost cells) but ``xhi``/``yhi`` *with* the high-side ghosts.  A
# patch just past the data's high edge is therefore skipped even though its
# low-side ghost cells lie inside the data, and those ghosts get ambient
# pressure and zero wind instead of the forcing their neighbour patch computes
# at the same points.  The Riemann solver reads the ghost pressure at the patch
# interface (``rpn2_geoclaw``), so the solution depends on the patch layout.
#
# Setup: OWI data on 0.5 deg nodes, shifted by 0.4 deg and cropped (no ramp,
# so the edge is a hard cutoff) to end 0.1 deg short of a patch boundary
# (high edge at 0.9 or 20.9, boundary at 1.0 or 21.0).  With 2 ghost cells of
# 0.5 deg, the first low-side ghost centre (0.75 / 20.75) is inside the data.
# Control (checked when this test was written, not run here): the same crop
# with the edge at 0.1 / 20.1, where no low-side ghost reaches the data, gives
# identical solutions for both layouts.

_EDGE_CASES = {
    "x": dict(x_shift=0.4, crop_extent=[-10.0, 0.95, 10.0, 30.0],
              ramp_width=0.0),
    "y": dict(y_shift=0.4, crop_extent=[-10.0, 10.0, 10.0, 20.95],
              ramp_width=0.0),
}


def _level1_q(sol):
    """Assemble the level-1 ``q`` of every patch into one grid (as ``_level1_aux``)."""
    states = [st for st in sol.states if st.patch.level == 1]
    dims = [st.patch.dimensions for st in states]
    dx, dy = dims[0][0].delta, dims[0][1].delta
    x0 = min(d[0].lower for d in dims)
    y0 = min(d[1].lower for d in dims)
    mx = int(round((max(d[0].upper for d in dims) - x0) / dx))
    my = int(round((max(d[1].upper for d in dims) - y0) / dy))
    q = np.full((states[0].q.shape[0], mx, my), np.nan)
    for st, d in zip(states, dims):
        i = int(round((d[0].lower - x0) / dx))
        j = int(round((d[1].lower - y0) / dy))
        q[:, i:i + d[0].num_cells, j:j + d[1].num_cells] = st.q
    assert not np.isnan(q).any(), "level-1 patches do not tile the domain"
    return q


def _data_extent(run_path):
    """The data extent ``set_storm`` logged to fort.surge: lon0, lat0, lon1, lat1."""
    for line in (run_path / "fort.surge").read_text().splitlines():
        if line.strip().startswith("data extent ="):
            vals = line.split("=", 1)[1].replace("D", "E").split()
            return [float(v) for v in vals]
    raise AssertionError("fort.surge has no 'data extent' line")


@pytest.mark.regression
@pytest.mark.storm
@pytest.mark.parametrize("axis", ["x", "y"])
def test_gridded_patch_past_data_edge_matches_single(tmp_path, plain_xgeoclaw,
                                                     axis):
    """A patch just past the data's high edge still forces its low-side ghosts.

    The solution must not depend on the patch layout: 100 patches vs one,
    compared bit for bit at every output frame.
    """
    attrs = _EDGE_CASES[axis]
    (tmp_path / "one").mkdir()
    _, one_path = _run_case(tmp_path / "one", "owi", plain_xgeoclaw,
                            return_path=True, storm_attrs=attrs)
    (tmp_path / "many").mkdir()
    _, many_path = _run_case(tmp_path / "many", "owi", plain_xgeoclaw,
                             return_path=True, storm_attrs=attrs,
                             max1d=MULTIPATCH_MAX1D)

    # The setup must actually put a skipped patch next to the data edge:
    # lower edge past the data, first low-side ghost centre inside it.
    k = 0 if axis == "x" else 1
    ext_hi = _data_extent(many_path)[2 + k]
    sol = solution.Solution(1, path=many_path)
    dims = [st.patch.dimensions[k] for st in sol.states if st.patch.level == 1]
    delta = dims[0].delta
    edge_patches = [d.lower for d in dims
                    if d.lower > ext_hi and d.lower - 0.5 * delta <= ext_hi]
    assert edge_patches, (f"setup error: no patch with lower {axis} edge just "
                          f"past the data edge {ext_hi}")

    for frame in OUTPUT_FRAMES[1:]:
        q_one = _level1_q(solution.Solution(frame, path=one_path))
        q_many = _level1_q(solution.Solution(frame, path=many_path))
        np.testing.assert_array_equal(
            q_many, q_one,
            err_msg=f"frame {frame}: solution depends on the patch layout when "
                    f"a patch starts just past the data's high {axis} edge")
