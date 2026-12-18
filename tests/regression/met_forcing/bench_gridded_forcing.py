#!/usr/bin/env python
"""Wall-time benchmark for gridded met forcing (PR 2 before/after profile).

Runs the met-forcing regression setup on a finer GeoClaw grid with OWI forcing
data at several resolutions, for each spatial interpolation scheme, and fits

    T = T0 + c * (N_lon + N_lat)     and     T = T0 + c * N_lon * N_lat

as in the derecho3 timing analysis (dev/design/gridded_met_interp.md), and
reports the excess wall time of the finest data grid over the coarsest.  With
the PR 1 code, per-call cost grows with the data grid (full-field time
interpolation on every patch call; for 'legacy', also the O(N) search per
cell).  After PR 2 the cost should no longer depend on the data grid, so the
excess should drop to about zero.

Runs are interleaved: each repeat makes one pass over every (scheme, spacing)
case in a shuffled order, and the best of the repeats is kept per case, so
drift during the session (thermal state, background load) spreads over all
cases instead of landing on one.  Bilinear also runs at 0.125 and 0.1 deg data,
where the full-field time interpolation of PR 1 is large enough to measure
above run-to-run noise; legacy stops at 0.25 deg because its per-cell search
makes finer spacings take minutes per run.

Not collected by pytest.  Usage:

    python bench_gridded_forcing.py [--exe PATH] [--repeat 3] [--out results.json]

Without --exe it builds xgeoclaw (no OpenMP, no NetCDF) in a temporary
directory.  Runs are serial.
"""

import argparse
import json
import os
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

testdir = Path(__file__).parent
sys.path.insert(0, str(testdir))

import clawpack.geoclaw.test as gtest                       # noqa: E402
from test_met_forcing_aux import TIME_OFFSET, _flat_topo   # noqa: E402

NUM_CELLS = 200              # 0.05 deg cells on the [-5,5]x[15,25] domain
MAX1D = 40                   # 5x5 level-1 patches
MET_EXTENT = (-35.0, 35.0, 0.0, 40.0)     # met data well beyond the domain
RESOLUTIONS = {"bilinear": (0.1, 0.125, 0.25, 0.5, 1.0, 1.5),
               "legacy": (0.25, 0.5, 1.0, 1.5)}
SCHEMES = tuple(RESOLUTIONS)


def write_forcing(sub, h, scheme):
    """Moving Gaussian vortex as OWI WIN/PRE at spacing *h*; returns descriptor."""
    from clawpack.geoclaw.met.data_storms import OWIData
    from clawpack.geoclaw.met.gridded import GriddedMetForcing
    import warnings

    x0, x1, y0, y1 = MET_EXTENT
    lon = x0 + h * np.arange(int(round((x1 - x0) / h)) + 1)
    lat = y0 + h * np.arange(int(round((y1 - y0) / h)) + 1)
    hours = np.array([0.0, 3.0, 6.0, 9.0])
    time_axis = TIME_OFFSET + (hours * 3600.0).astype("timedelta64[s]")
    LON, LAT = np.meshgrid(lon, lat, indexing="xy")
    shape = (len(hours),) + LON.shape
    u, v, p = np.empty(shape), np.empty(shape), np.empty(shape)
    for k, hr in enumerate(hours):
        cx, cy = hr / 9.0, 20.0 + hr / 18.0
        env = np.exp(-((LON - cx) ** 2 + (LAT - cy) ** 2) / 4.0)
        u[k] = -20.0 * (LAT - cy) * env
        v[k] = 20.0 * (LON - cx) * env
        p[k] = 101300.0 - 6000.0 * env
    data = OWIData(time=time_axis, longitude=lon, latitude=lat,
                   wind_u=u, wind_v=v, pressure=p)
    forcing = GriddedMetForcing().to_owi(data, sub / "met.PRE", sub / "met.WIN")
    forcing.spatial_interp = scheme
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        forcing.write_data(sub / "met.storm")
    return sub / "met.storm", len(lon), len(lat)


def run_once(sub, exe):
    env = dict(os.environ, OMP_NUM_THREADS="1")
    start = time.perf_counter()
    subprocess.run([str(exe)], cwd=sub, env=env, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return time.perf_counter() - start


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--exe", type=Path)
    ap.add_argument("--repeat", type=int, default=3)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--schemes", nargs="+", default=list(SCHEMES))
    ap.add_argument("--seed", type=int, default=0,
                    help="seed for the per-repeat shuffle of the run order")
    args = ap.parse_args()

    work = Path(tempfile.mkdtemp(prefix="met_bench_"))
    exe = args.exe
    if exe is None:
        builder = gtest.GeoClawTestRunner(work / "build", test_path=testdir)
        (work / "build").mkdir()
        builder.build_executable()
        exe = work / "build" / builder.executable_name
    commit = subprocess.run(["git", "-C", str(testdir), "rev-parse", "--short",
                             "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "-C", str(testdir), "status",
                                 "--porcelain", "--untracked-files=no"],
                                capture_output=True, text=True).stdout.strip())

    results = []
    for scheme in args.schemes:
        for h in RESOLUTIONS[scheme]:
            sub = work / f"{scheme}_{h}"
            sub.mkdir()
            topo = sub / "flat.tt3"
            _flat_topo(topo)
            storm_path, nlon, nlat = write_forcing(sub, h, scheme)
            runner = gtest.GeoClawTestRunner(sub, test_path=testdir)
            runner.set_data(forcing="data", topo_path=str(topo),
                            storm_path=str(storm_path), num_cells=NUM_CELLS,
                            max1d=MAX1D)
            runner.write_data()
            results.append({"scheme": scheme, "h": h, "nlon": nlon,
                            "nlat": nlat, "dir": sub, "all_wall_s": []})

    rng = np.random.default_rng(args.seed)
    for k in range(args.repeat):
        for i in rng.permutation(len(results)):
            r = results[i]
            r["all_wall_s"].append(run_once(r["dir"], exe))
        print(f"pass {k + 1}/{args.repeat} done", flush=True)

    for r in results:
        times = r.pop("all_wall_s")
        del r["dir"]
        r["wall_s"] = min(times)
        r["spread_s"] = max(times) - min(times)
        r["all_wall_s"] = times
        print(f"{r['scheme']:8s} h={r['h']:<5} N={r['nlon']}+{r['nlat']:<4} "
              f"wall={r['wall_s']:7.2f} s  (spread {r['spread_s']:.2f} s)")

    # Two cost models: O(N_lon + N_lat) per cell (a linear search, as in the
    # legacy path) and O(N_lon * N_lat) per patch call (full-field time
    # interpolation, PR 1).  Report both fits and the excess over the
    # coarsest data grid; after PR 2 the excess should be about zero.
    fits = {}
    for scheme in args.schemes:
        rows = sorted((r for r in results if r["scheme"] == scheme),
                      key=lambda r: r["nlon"] + r["nlat"])
        t = np.array([r["wall_s"] for r in rows])
        fit = {}
        for model, n in (("sum", [r["nlon"] + r["nlat"] for r in rows]),
                         ("product", [r["nlon"] * r["nlat"] for r in rows])):
            n = np.asarray(n, dtype=float)
            c, t0 = np.polyfit(n, t, 1)
            rms = float(np.sqrt(np.mean((t0 + c * n - t) ** 2)))
            fit[model] = {"T0_s": float(t0), "c_s": float(c),
                          "rms_resid_s": rms}
        excess = t[-1] - t[0]
        fit["excess_finest_over_coarsest_s"] = float(excess)
        fit["excess_share_at_finest"] = float(excess / t[-1])
        fits[scheme] = fit
        print(f"{scheme:8s} excess at h={rows[-1]['h']} over "
              f"h={rows[0]['h']}: {excess:.2f} s ({excess / t[-1]:.0%}); "
              f"fit rms: sum {fit['sum']['rms_resid_s']:.3f} s, "
              f"product {fit['product']['rms_resid_s']:.3f} s")

    if args.out:
        args.out.write_text(json.dumps({
            "commit": commit, "dirty": dirty, "machine": platform.platform(),
            "processor": platform.processor(), "num_cells": NUM_CELLS,
            "max1d": MAX1D, "met_extent": MET_EXTENT, "repeat": args.repeat,
            "seed": args.seed, "results": results,
            "fits": fits}, indent=2))


if __name__ == "__main__":
    main()
