"""Exact-solution tests for Lagrangian gauges in uniform flow (#758, #785).

The flow is uniform and steady (flat bottom, h = 10, hu = 13, no friction),
so a Lagrangian gauge moves with u = 1.3 exactly, and forward Euler advection
is exact.  Each record must therefore satisfy

    x(t) - x(t0) = u (t - t0),   y(t) = y(t0)

to round-off, at its own time stamp (#785), and the positions must not
depend on ``min_time_increment`` (#758).  No regression data is needed.
"""

from pathlib import Path
import shutil

import numpy as np
import pytest

import clawpack.geoclaw.test as test
from clawpack.clawutil import runclaw
from clawpack.clawutil.util import fullpath_import
from clawpack.pyclaw.gauges import GaugeSolution

U = 13.0 / 10.0  # hu / h from maketopo.py
MIN_TIME_INCREMENT = 0.5

# Lagrangian gauges: gauge number -> (x0, y0).  With the AMR patches of this
# setrun.py (checked 2026-12-09), over 0 <= t <= 8:
#   1 moves from level 3 to level 2 (near x = 51.2)
#   2 moves from level 2 to level 1 (near x = 64.3)
#   3 stays on level 3, 4 stays on level 1
LAGRANGIAN = {1: (42.0, 35.0), 2: (58.0, 35.0), 3: (35.0, 27.0),
              4: (10.0, 35.0)}
ONE_LEVEL = (3, 4)
CHANGES_LEVEL = (1, 2)


def _read(path, gaugeno):
    gauge = GaugeSolution(gaugeno, path=str(path))
    levels = np.loadtxt(Path(path) / f"gauge{gaugeno:05d}.txt",
                        comments='#', usecols=0)
    return gauge.t, gauge.q[1, :], gauge.q[2, :], levels


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """Run the example twice: recording every step, and with
    min_time_increment = MIN_TIME_INCREMENT.  Returns the two output paths."""
    tmp_path = tmp_path_factory.mktemp("advect_particles")
    example_dir = Path(__file__).parent
    runner = test.GeoClawTestRunner(tmp_path, test_path=example_dir)

    maketopo = fullpath_import(example_dir / "maketopo.py")
    maketopo.maketopo(tmp_path)
    maketopo.makeqinit(tmp_path)

    runner.set_data()
    rundata = runner.rundata
    rundata.clawdata.num_output_times = 1
    rundata.clawdata.tfinal = 8.0
    rundata.gaugedata.gauges = []
    rundata.gaugedata.gtype = {}
    for gaugeno, (x0, y0) in LAGRANGIAN.items():
        rundata.gaugedata.gauges.append([gaugeno, x0, y0, 0.0, 1e10])
        rundata.gaugedata.gtype[gaugeno] = 'lagrangian'
    rundata.gaugedata.display_format = 'e26.16'  # full precision in t, x, y
    rundata.gaugedata.min_time_increment = 0.0
    runner.write_data()
    runner.build_executable()
    runner.run_code()

    mti_path = tmp_path / "mti"
    mti_path.mkdir()
    for name in ("flat.tt3", "qinit.xyz", runner.executable_name):
        shutil.copy(tmp_path / name, mti_path)
    rundata.gaugedata.min_time_increment = MIN_TIME_INCREMENT
    runner.write_data(mti_path)
    runclaw.runclaw(xclawcmd=mti_path / runner.executable_name,
                    rundir=mti_path, outdir=mti_path,
                    overwrite=True, restart=False)
    return tmp_path, mti_path


def _check_exact_path(t, x, y, x0, y0, gaugeno):
    np.testing.assert_allclose(x - x0, U * (t - t[0]), rtol=0, atol=1e-10,
                               err_msg=f"gauge {gaugeno}: x(t)")
    np.testing.assert_allclose(y, y0, rtol=0, atol=1e-12,
                               err_msg=f"gauge {gaugeno}: y(t)")


@pytest.mark.regression
@pytest.mark.parametrize("gaugeno", ONE_LEVEL)
def test_lagrangian_gauge_path(runs, gaugeno):
    every_step_path, mti_path = runs
    x0, y0 = LAGRANGIAN[gaugeno]
    t, x, y, levels = _read(every_step_path, gaugeno)
    assert len(t) > 20, f"gauge {gaugeno}: only {len(t)} records"
    assert len(np.unique(levels)) == 1

    # First record is the initial location at t0 (#785)
    assert t[0] == 0.0
    assert x[0] == x0 and y[0] == y0, \
        f"gauge {gaugeno}: first record at ({x[0]}, {y[0]})"

    # Exact path at every time stamp (#785).  A position labelled one step
    # early is off by u*dt, between 0.02 and 0.2 here.
    _check_exact_path(t, x, y, x0, y0, gaugeno)

    # With min_time_increment > dt the gauge still moves every step (#758)
    ts, xs, ys, _ = _read(mti_path, gaugeno)
    assert len(ts) < len(t)
    assert np.all(np.diff(ts) >= MIN_TIME_INCREMENT - 1e-12)
    _check_exact_path(ts, xs, ys, x0, y0, gaugeno)

    # and records the same positions at the common time stamps
    common, i, j = np.intersect1d(t, ts, return_indices=True)
    assert len(common) == len(ts)
    np.testing.assert_array_equal(x[i], xs[j])
    np.testing.assert_array_equal(y[i], ys[j])


@pytest.mark.regression
@pytest.mark.xfail(strict=True, reason=(
    "A Lagrangian gauge that leaves a fine patch during a coarse step is "
    "next advanced at the end of that coarse step, so it misses the rest of "
    "the step: the path lags by u*(remaining time), here 0.02 (level 3 to 2) "
    "and 0.17 (level 2 to 1).  Pre-existing; needs an AMR time-sync decision."))
@pytest.mark.parametrize("gaugeno", CHANGES_LEVEL)
def test_lagrangian_gauge_path_across_levels(runs, gaugeno):
    every_step_path, _ = runs
    x0, y0 = LAGRANGIAN[gaugeno]
    t, x, y, levels = _read(every_step_path, gaugeno)
    assert len(np.unique(levels)) > 1, \
        f"gauge {gaugeno} no longer changes AMR level; pick another start"
    _check_exact_path(t, x, y, x0, y0, gaugeno)


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
