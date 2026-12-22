#!/usr/bin/env python

r"""Tools for checking gauge output.

A gauge in a cell the solver considers dry records the bed elevation for as
long as it stays dry, because `eta = h + B` and `h` is zero.  Plotted against
an observed water level that looks like a flat stretch of record rather than
an error, so a gauge comparison can be meaningless without looking wrong.
This is easy to miss when a gauge is dry for only part of its record, or only
while it sits on a coarse AMR level.

`check_gauges_wet` reports it.  It warns rather than raising, because a dry
gauge is sometimes expected: an overland gauge before the water arrives is
correctly dry.
"""

from __future__ import absolute_import, print_function

import os
import glob
import re
import warnings

import numpy as np

from clawpack.pyclaw.gauges import GaugeSolution

# GeoClaw's own default; the run's value is used instead when it can be read.
DEFAULT_DRY_TOLERANCE = 1.0e-3


def _dry_tolerance_from_run(path):
    """The run's dry_tolerance from geoclaw.data, or None if not found.

    Looked up rather than assumed so that a check cannot silently disagree
    with the run it is checking.  geoclaw.data normally sits beside the
    output directory, sometimes inside it.
    """
    for candidate in (os.path.join(path, 'geoclaw.data'),
                      os.path.join(path, os.pardir, 'geoclaw.data')):
        if os.path.exists(candidate):
            with open(candidate) as data_file:
                match = re.search(r'^(.*?)\s*=:\s*dry_tolerance',
                                  data_file.read(), re.M)
            if match:
                return float(match.group(1))
    return None


def check_gauges_wet(path='_output', gauge_ids=None, dry_tolerance=None,
                     h_index=0, eta_index=-1, verbose=True):
    r"""Report gauges that were dry for all or part of their record.

    :Input:
     - *path* (str) output directory holding the gauge files.
     - *gauge_ids* (list) gauges to check; by default every gauge found.
     - *dry_tolerance* (float) depth at or below which a cell is dry.  By
       default the run's own value from geoclaw.data, falling back to
       GeoClaw's default of 1e-3.
     - *h_index*, *eta_index* (int) rows of `q` holding depth and surface.
       The defaults suit 2d shallow water output, where GeoClaw appends eta
       as the last field.
     - *verbose* (bool) print a table.

    :Output:
     A list of dicts, one per gauge that was dry at any time, each with the
     gauge id, its location, the fraction of the record that was dry, the
     first and last dry times, and the bed elevation on each AMR level the
     gauge visited.  A gauge wet throughout does not appear.

     Warns (does not raise) if any gauge was dry.
    """
    if dry_tolerance is None:
        dry_tolerance = _dry_tolerance_from_run(path)
        if dry_tolerance is None:
            dry_tolerance = DEFAULT_DRY_TOLERANCE

    if gauge_ids is None:
        gauge_ids = sorted(int(re.search(r'gauge(\d+)\.txt',
                                         os.path.basename(f)).group(1))
                           for f in glob.glob(os.path.join(path, 'gauge*.txt')))

    reports = []
    for gauge_id in gauge_ids:
        gauge = GaugeSolution(gauge_id, path=path)
        h = gauge.q[h_index, :]
        eta = gauge.q[eta_index, :]
        bed = eta - h
        dry = h <= dry_tolerance
        if not dry.any():
            continue

        # Bed elevation per AMR level: a gauge can sit on land at one level
        # and in water at a finer one, which is the usual reason a record is
        # dry for only part of its length.
        by_level = {}
        for level in np.unique(gauge.level):
            on_level = gauge.level == level
            by_level[int(level)] = (float(np.median(bed[on_level])),
                                    float(dry[on_level].mean()))

        reports.append({
            'id': gauge.id,
            'location': gauge.location,
            'dry_fraction': float(dry.mean()),
            't_dry_first': float(gauge.t[dry].min()),
            't_dry_last': float(gauge.t[dry].max()),
            't_range': (float(gauge.t.min()), float(gauge.t.max())),
            'bed_by_level': by_level,
            'dry_tolerance': dry_tolerance,
        })

    if reports and verbose:
        print("Gauges dry for part or all of their record "
              "(dry_tolerance = %g):" % dry_tolerance)
        print("%6s %22s %9s %22s" % ("gauge", "location", "dry", "dry over"))
        for report in reports:
            location = ", ".join("%.4f" % v for v in report['location'])
            print("%6d %22s %8.1f%% %10.1f to %-10.1f"
                  % (report['id'], location, 100 * report['dry_fraction'],
                     report['t_dry_first'], report['t_dry_last']))
            for level, (bed_level, dry_fraction) in \
                    sorted(report['bed_by_level'].items()):
                print("%31s level %d: bed %7.2f, dry %5.1f%%"
                      % ("", level, bed_level, 100 * dry_fraction))

    if reports:
        warnings.warn("%d of %d gauges were dry for part or all of their "
                      "record and report the bed elevation there: %s"
                      % (len(reports), len(gauge_ids),
                         ", ".join(str(r['id']) for r in reports)),
                      UserWarning, stacklevel=2)
    return reports


if __name__ == '__main__':
    import sys
    check_gauges_wet(sys.argv[1] if len(sys.argv) > 1 else '_output')
