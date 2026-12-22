#!/usr/bin/env python

r"""Tests for clawpack.geoclaw.gauge_tools."""

import os
import tempfile
import shutil

import numpy as np
import pytest

from clawpack.pyclaw.gauges import GaugeSolution
from clawpack.geoclaw.gauge_tools import check_gauges_wet


def write_gauge(path, gauge_id, level, h, eta, location=(-77.0, 35.5)):
    """Write a synthetic gauge file with a known depth and surface history."""
    gauge = GaugeSolution()
    gauge.id = gauge_id
    gauge.location = location
    gauge.gtype = 'stationary'
    gauge.level = np.asarray(level, dtype=np.int64)
    gauge.t = np.arange(len(h), dtype=float)
    zeros = np.zeros(len(h))
    gauge.q = np.vstack([np.asarray(h, dtype=float), zeros, zeros,
                         np.asarray(eta, dtype=float)])
    gauge.write(path=path)


@pytest.mark.python
class TestCheckGaugesWet:

    def setup_method(self):
        self.path = tempfile.mkdtemp()

    def teardown_method(self):
        shutil.rmtree(self.path, ignore_errors=True)

    def test_wet_gauge_is_not_reported(self):
        write_gauge(self.path, 1, [6] * 4, h=[1.0, 2.0, 3.0, 2.0],
                    eta=[-3.0, -2.0, -1.0, -2.0])
        with _no_warning():
            assert check_gauges_wet(self.path, verbose=False) == []

    def test_dry_throughout_reports_the_bed(self):
        # h = 0 everywhere, so eta is the bed elevation: the failure mode
        # this exists to catch.
        write_gauge(self.path, 2, [4] * 3, h=[0.0, 0.0, 0.0],
                    eta=[2.5, 2.5, 2.5])
        with pytest.warns(UserWarning):
            reports = check_gauges_wet(self.path, verbose=False)
        assert len(reports) == 1
        assert reports[0]['id'] == 2
        assert reports[0]['dry_fraction'] == 1.0
        assert reports[0]['bed_by_level'][4][0] == pytest.approx(2.5)

    def test_partly_dry_reports_the_span(self):
        write_gauge(self.path, 3, [6] * 5, h=[0.0, 0.0, 1.0, 2.0, 1.0],
                    eta=[0.5, 0.5, 1.5, 2.5, 1.5])
        with pytest.warns(UserWarning):
            report = check_gauges_wet(self.path, verbose=False)[0]
        assert report['dry_fraction'] == pytest.approx(2.0 / 5.0)
        assert report['t_dry_first'] == pytest.approx(0.0)
        assert report['t_dry_last'] == pytest.approx(1.0)
        assert report['t_range'] == (0.0, 4.0)

    def test_bed_is_reported_per_level(self):
        # The real case this comes from: a gauge on land at a coarse level
        # and in water once a finer level covers it, dry only while coarse.
        write_gauge(self.path, 4, [2, 2, 6, 6], h=[0.0, 0.0, 4.6, 4.7],
                    eta=[3.5, 3.5, 0.0, 0.1])
        with pytest.warns(UserWarning):
            report = check_gauges_wet(self.path, verbose=False)[0]
        assert report['bed_by_level'][2] == (pytest.approx(3.5),
                                             pytest.approx(1.0))
        assert report['bed_by_level'][6] == (pytest.approx(-4.6),
                                             pytest.approx(0.0))

    def test_dry_tolerance_comes_from_the_run(self):
        # A film 1e-2 deep is wet at GeoClaw's default tolerance and dry at
        # the one this run actually used; the check must follow the run.
        write_gauge(self.path, 5, [6] * 3, h=[1.0e-2] * 3, eta=[0.0] * 3)
        assert check_gauges_wet(self.path, verbose=False) == []
        with open(os.path.join(self.path, 'geoclaw.data'), 'w') as data_file:
            data_file.write('   1.000000e-01   =: dry_tolerance\n')
        with pytest.warns(UserWarning):
            reports = check_gauges_wet(self.path, verbose=False)
        assert reports[0]['dry_tolerance'] == pytest.approx(0.1)

    def test_only_requested_gauges_are_checked(self):
        write_gauge(self.path, 6, [6] * 2, h=[0.0, 0.0], eta=[1.0, 1.0])
        write_gauge(self.path, 7, [6] * 2, h=[1.0, 1.0], eta=[0.0, 0.0])
        with pytest.warns(UserWarning):
            reports = check_gauges_wet(self.path, gauge_ids=[6], verbose=False)
        assert [r['id'] for r in reports] == [6]
        assert check_gauges_wet(self.path, gauge_ids=[7], verbose=False) == []


class _no_warning:
    """Assert that no UserWarning is raised in the block."""
    def __enter__(self):
        import warnings
        self._ctx = warnings.catch_warnings(record=True)
        self._log = self._ctx.__enter__()
        import warnings as w
        w.simplefilter("always")
        return self

    def __exit__(self, *exc):
        log = [w for w in self._log if issubclass(w.category, UserWarning)]
        self._ctx.__exit__(*exc)
        assert not log, "unexpected warning: %s" % [str(w.message) for w in log]
        return False
