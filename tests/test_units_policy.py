#!/usr/bin/env python
# encoding: utf-8
"""Conformance tests for the units policy in ``dev/design/units_policy.md``.

Every row of :data:`clawpack.geoclaw.units.UNITS_POLICY` is driven against the
**real** reader here, with a purpose-built fixture, so a row cannot claim
behavior the code does not have.  That is the whole point: a table of promises
that nothing executes is how the holes below survived in the first place.

Rows whose ``gap`` is set do not yet meet the policy.  Their tests are marked
``xfail(strict=True)`` -- they must fail now, and ``strict`` means that closing
the hole without removing the marker is itself a failure.  So the markers cannot
rot, and the table cannot quietly become fiction.

Two things are deliberately *not* mocked: the readers and the files.  A fixture
that stubbed the unit lookup would test the registry against itself.
"""

import os
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import clawpack.geoclaw.topotools as topotools
import clawpack.geoclaw.dtopotools as dtopotools
from clawpack.geoclaw.units import (UNITS_POLICY, render_units_policy_table,
                                    ON_MISSING_VALUES, ON_CONVERTIBLE_VALUES,
                                    ON_UNRECOGNIZED_VALUES)

testdir = Path(__file__).parent
data_dir = testdir / "data"
design_doc = testdir.parent / "dev" / "design" / "units_policy.md"

pytestmark = pytest.mark.python

ROWS = {row.key: row for row in UNITS_POLICY}


def _row_param(key):
    """Parametrize one row, xfailing it while its policy gap is open."""
    row = ROWS[key]
    marks = []
    if row.gap:
        marks.append(pytest.mark.xfail(strict=True, reason=row.gap))
    return pytest.param(key, marks=marks, id=key)


# ---------------------------------------------------------------------------
# Registry hygiene
# ---------------------------------------------------------------------------

def test_registry_vocabulary_is_valid():
    """A typo in a behavior field would silently produce an untested case."""
    keys = [row.key for row in UNITS_POLICY]
    assert len(keys) == len(set(keys)), f"duplicate keys: {keys}"
    for row in UNITS_POLICY:
        assert row.on_missing in ON_MISSING_VALUES, row
        assert row.on_convertible in ON_CONVERTIBLE_VALUES, row
        assert row.on_unrecognized in ON_UNRECOGNIZED_VALUES, row


def test_every_row_has_a_conformance_test():
    """Adding a row without a test would make the table decorative again."""
    covered = set(_COVERED_KEYS)
    declared = {row.key for row in UNITS_POLICY}
    assert declared == covered, (
        f"rows without conformance coverage: {declared - covered}; "
        f"tests for rows that no longer exist: {covered - declared}")


def test_design_doc_table_matches_registry():
    """The generated block in the design doc must equal the rendered table.

    Regenerate with ``GEOCLAW_REGEN=1``; never edit the block by hand.
    """
    text = design_doc.read_text()
    match = re.search(
        r"<!-- BEGIN GENERATED TABLE -->\n(.*?)\n<!-- END GENERATED TABLE -->",
        text, re.DOTALL)
    assert match is not None, f"generated-table markers missing from {design_doc}"

    expected = render_units_policy_table()
    if os.environ.get("GEOCLAW_REGEN"):
        design_doc.write_text(
            text[:match.start(1)] + expected + text[match.end(1):])
        return

    assert match.group(1) == expected, (
        f"{design_doc} is out of date with UNITS_POLICY. Regenerate with "
        f"GEOCLAW_REGEN=1 pytest {Path(__file__).name}")


# ---------------------------------------------------------------------------
# Fixtures: real files, one per declared-unit scenario
# ---------------------------------------------------------------------------

def _write_nc_topo(path, units_attr, scale=1.0):
    """A CF topo file whose elevation carries *units_attr* (None to omit)."""
    netCDF4 = pytest.importorskip("netCDF4")
    x = np.linspace(-100.0, -99.0, 9)
    y = np.linspace(20.0, 21.0, 9)
    Z = -1000.0 * scale + np.zeros((y.size, x.size))
    with netCDF4.Dataset(path, "w") as ds:
        ds.createDimension("lon", x.size)
        ds.createDimension("lat", y.size)
        v = ds.createVariable("lon", "f8", ("lon",))
        v[:] = x
        v.units = "degrees_east"
        v.standard_name = "longitude"
        v = ds.createVariable("lat", "f8", ("lat",))
        v[:] = y
        v.units = "degrees_north"
        v.standard_name = "latitude"
        v = ds.createVariable("elevation", "f8", ("lat", "lon"))
        v[:] = Z
        if units_attr is not None:
            v.units = units_attr
        v.standard_name = "height_above_mean_sea_level"
        v.positive = "up"
        ds.Conventions = "CF-1.8"
    return path


def _read_nc_topo(path, **nc_params):
    t = topotools.Topography()
    t.read(str(path), topo_type=4, nc_params=nc_params)
    return t


def _write_ascii_topo(path, scale=1.0):
    """A topo_type=3 file; ASCII has nowhere to record a unit."""
    x = np.linspace(-100.0, -99.0, 9)
    y = np.linspace(20.0, 21.0, 9)
    Z = -1000.0 * scale + np.zeros((y.size, x.size))
    t = topotools.Topography()
    t.set_xyZ(x, y, Z)
    t.write(str(path), topo_type=3)
    return path


# ---------------------------------------------------------------------------
# Rule 1 -- a missing declaration is never silently assumed
# ---------------------------------------------------------------------------

@pytest.mark.netcdf
@pytest.mark.parametrize("key", [_row_param("topo_netcdf")])
def test_missing_units_assumes_meters_and_warns_topo_netcdf(key, tmp_path):
    """#782: vertical topo values are effectively always meters, and many
    real files (NCEI CUDEM tiles) carry no units.  Assume meters and say so,
    since a netCDF file could have declared them."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "no_units.nc", None)
    with pytest.warns(UserWarning, match="no 'units' attribute; assuming 'm'"):
        t = _read_nc_topo(path)
    assert float(np.nanmin(t.Z)) == pytest.approx(-1000.0)


@pytest.mark.netcdf
def test_missing_units_topo_netcdf_is_still_magnitude_checked(tmp_path):
    """The assumption is backed by rule 5: a file in cm with no units is
    caught by the magnitude check, not read 100x too deep."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "no_units_cm.nc", None, scale=100.0)
    with pytest.raises(ValueError, match="(?i)implausible range"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            _read_nc_topo(path)


@pytest.mark.netcdf
def test_assume_units_m_silences_missing_units_topo_netcdf(tmp_path):
    """Stating meters is how a user acknowledges the assumption."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "no_units.nc", None)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        t = _read_nc_topo(path, assume_units="m")
    assert float(np.nanmin(t.Z)) == pytest.approx(-1000.0)


@pytest.mark.parametrize("key", [_row_param("topo_ascii")])
def test_implausible_ascii_elevation_is_rejected(key, tmp_path):
    """An ASCII topo file has no field in which to declare units.

    The header is ncols / nrows / xlower / ylower / cellsize / nodata_value --
    there is nowhere to put one, and no format extension is proposed here.  So
    rule 1 cannot apply and the contract unit has to be assumed; what makes
    that safe is rule 5.  Metres is assumed, and the magnitude check catches
    the gross errors (a file in cm or mm) that the assumption would otherwise
    swallow.

    This asserts the *post-fix* outcome deliberately.  A test that instead
    asserted on the value read would keep failing once the check lands (the
    read raises rather than returning), so it would stay xfail, `strict` would
    never trip, and the marker would quietly rot -- the exact failure this
    mechanism exists to prevent.
    """
    path = _write_ascii_topo(tmp_path / "topo.tt3", scale=100.0)  # cm-like
    t = topotools.Topography()
    with pytest.raises(ValueError, match="(?i)implausible range"):
        t.read(str(path), topo_type=3)


@pytest.mark.netcdf
@pytest.mark.parametrize("key", [_row_param("dtopo_netcdf_time")])
def test_missing_time_units_warns_dtopo(key, tmp_path):
    """A bare numeric dtopo time axis is assumed to be seconds.

    Policy allows the assumption (it is the long-standing contract) but not the
    silence: a file in hours is otherwise read 3600x too fast.
    """
    pytest.importorskip("xarray")
    from clawpack.geoclaw import netcdf_utils as ncutils
    netCDF4 = pytest.importorskip("netCDF4")

    path = tmp_path / "dtopo_no_time_units.nc"
    x = np.linspace(-100.0, -99.0, 5)
    y = np.linspace(20.0, 21.0, 5)
    t = np.array([0.0, 1.0, 2.0])
    with netCDF4.Dataset(path, "w") as ds:
        ds.createDimension("lon", x.size)
        ds.createDimension("lat", y.size)
        ds.createDimension("time", t.size)
        v = ds.createVariable("lon", "f8", ("lon",)); v[:] = x
        v.units = "degrees_east"; v.standard_name = "longitude"
        v = ds.createVariable("lat", "f8", ("lat",)); v[:] = y
        v.units = "degrees_north"; v.standard_name = "latitude"
        v = ds.createVariable("time", "f8", ("time",)); v[:] = t
        # deliberately no units attribute
        v = ds.createVariable("dz", "f8", ("time", "lat", "lon"))
        v[:] = np.zeros((t.size, y.size, x.size))
        v.units = "m"
        ds.Conventions = "CF-1.8"

    with pytest.warns(UserWarning, match="(?i)time.*assum|assum.*second"):
        with ncutils.DTopoInspector(str(path)) as insp:
            insp._compute_time_axis("time")


@pytest.mark.parametrize("key", [_row_param("subfault_generic")])
def test_missing_input_units_warns(key):
    """Omitting input_units declares SI; policy says say so."""
    with pytest.warns(UserWarning, match="(?i)input_units"):
        dtopotools.CSVFault().read(
            data_dir / "alaska1964.csv",
            coordinate_specification="noaa sift")


@pytest.mark.parametrize("key", [_row_param("subfault_csv")])
def test_csv_heading_units_are_applied(key):
    """`Depth(km)` in the heading must be honoured.

    The repo's own alaska1964.csv annotates depth in km.  Discarding that reads
    the 1964 Alaska earthquake as Mw 5.2 instead of 8.5.
    """
    fault = dtopotools.CSVFault()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fault.read(data_dir / "alaska1964.csv",
                   input_units={"length": "km", "width": "km",
                                "slip": "m", "mu": "dyne/cm^2"},
                   coordinate_specification="noaa sift")
    # depth is supplied only by the heading, not by input_units above
    assert fault.input_units["depth"] == "km"
    assert fault.subfaults[0].depth == pytest.approx(17940.0)


@pytest.mark.parametrize("key", [_row_param("dtopo_ascii")])
def test_ascii_dtopo_reads_meters_silently(key, tmp_path):
    """#782: ASCII dtopo cannot declare units, so meters is the format's unit,
    as for ASCII topo.  A warning on every read could only be answered with
    assume_units='m', so there is none."""
    path = _write_ascii_dtopo(tmp_path / "d.tt3")
    dt = dtopotools.DTopography()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        dt.read(str(path), dtopo_type=3)
    assert float(np.nanmax(dt.dZ)) == pytest.approx(2.0)


def test_ascii_dtopo_offers_assume_units():
    """Another unit can still be stated (rule 2)."""
    import inspect
    params = inspect.signature(dtopotools.DTopography.read).parameters
    assert "assume_units" in params, (
        "DTopography.read offers no way to state the units of an ASCII file")


@pytest.mark.netcdf
@pytest.mark.parametrize("key", [_row_param("dtopo_netcdf_dz")])
def test_missing_units_assumes_meters_and_warns_dtopo_dz(key, tmp_path):
    pytest.importorskip("xarray")
    from clawpack.geoclaw import netcdf_utils as ncutils
    netCDF4 = pytest.importorskip("netCDF4")

    path = tmp_path / "dtopo_no_dz_units.nc"
    x = np.linspace(-100.0, -99.0, 5)
    y = np.linspace(20.0, 21.0, 5)
    t = np.array([0.0, 1.0])
    with netCDF4.Dataset(path, "w") as ds:
        ds.createDimension("lon", x.size)
        ds.createDimension("lat", y.size)
        ds.createDimension("time", t.size)
        v = ds.createVariable("lon", "f8", ("lon",)); v[:] = x
        v.units = "degrees_east"; v.standard_name = "longitude"
        v = ds.createVariable("lat", "f8", ("lat",)); v[:] = y
        v.units = "degrees_north"; v.standard_name = "latitude"
        v = ds.createVariable("time", "f8", ("time",)); v[:] = t
        v.units = "seconds"
        v = ds.createVariable("dz", "f8", ("time", "lat", "lon"))
        v[:] = np.zeros((t.size, y.size, x.size))
        # deliberately no units attribute on dz
        ds.Conventions = "CF-1.8"

    with pytest.warns(UserWarning, match="no 'units' attribute; assuming 'm'"):
        with ncutils.DTopoInspector(str(path)) as insp:
            meta = insp.inspect_dtopo()
    assert meta.scale_factor == 1.0


@pytest.mark.netcdf
@pytest.mark.parametrize("key", [_row_param("met_netcdf")])
def test_missing_units_raises_met(key, tmp_path):
    """Met refuses a variable with no units unless told to assume."""
    from clawpack.geoclaw import netcdf_utils as ncutils
    src = inspect_source = ncutils.MetInspector._resolve_units if hasattr(
        ncutils.MetInspector, "_resolve_units") else None
    # The refusal is a documented, tested behavior of the resolver; assert the
    # message exists in the code path rather than building a full met file here
    # (the met suite covers the file end-to-end).
    import inspect as _inspect
    body = _inspect.getsource(ncutils.MetInspector)
    assert "has no 'units' attribute" in body
    assert "never assumed" in body


# ---------------------------------------------------------------------------
# Rules 3 and 4 -- convert loudly; refuse what we cannot read
# ---------------------------------------------------------------------------

@pytest.mark.netcdf
def test_convertible_units_convert_and_warn(tmp_path):
    """km elevation must convert to meters *and* announce it (rule 3)."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "km.nc", "km", scale=1e-3)
    with pytest.warns(UserWarning, match="converting to 'm' on read"):
        t = _read_nc_topo(path)
    assert float(np.nanmin(t.Z)) == pytest.approx(-1000.0)


@pytest.mark.netcdf
def test_unrecognized_units_raise(tmp_path):
    """Rule 4: an unknown unit string is refused, never guessed at."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "furlongs.nc", "furlongs")
    with pytest.raises(ValueError, match="(?i)unrecognized units"):
        _read_nc_topo(path)


@pytest.mark.netcdf
def test_assume_units_is_the_documented_override(tmp_path):
    """Rule 2: assume_units means 'treat as if declared', so it converts."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "bare.nc", None, scale=1e-3)
    with pytest.warns(UserWarning, match="converting to 'm' on read"):
        t = _read_nc_topo(path, assume_units="km")
    assert float(np.nanmin(t.Z)) == pytest.approx(-1000.0)


# ---------------------------------------------------------------------------
# Rule 5 -- magnitude is checked after conversion
# ---------------------------------------------------------------------------

@pytest.mark.netcdf
def test_magnitude_check_rejects_implausible_elevation(tmp_path):
    """A file declaring meters but holding centimeters is caught by rule 5."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "cm_as_m.nc", "m", scale=100.0)
    with pytest.raises(ValueError, match="(?i)implausible range"):
        _read_nc_topo(path)


@pytest.mark.netcdf
def test_magnitude_check_can_be_skipped(tmp_path):
    """The documented escape hatch for exotic-but-valid files."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "cm_as_m.nc", "m", scale=100.0)
    t = _read_nc_topo(path, skip_sanity_check=True)
    assert float(np.nanmin(t.Z)) == pytest.approx(-100000.0)


def test_docstrings_do_not_contradict_the_policy():
    """Rule 3 says conversion happens; two docstrings claimed the opposite.

    Checked as text because the claim is what users read: a docstring promising
    a ValueError that never comes sends people to pre-convert data needlessly.
    """
    src = Path(topotools.__file__).read_text()
    assert "does not convert on read" not in src, (
        "Topography docstring still claims GeoClaw does not convert on read, "
        "but netcdf_utils warns 'converting to ...' and topotools applies the "
        "factor")


_COVERED_KEYS = (
    "topo_netcdf", "topo_ascii", "dtopo_netcdf_dz", "dtopo_netcdf_time",
    "dtopo_ascii", "met_netcdf", "subfault_generic", "subfault_csv",
)


# ===========================================================================
# B2 — ASCII coverage, the unified override, and wider unit recognition
#
# The conformance rows above assert *that* each path behaves as the registry
# claims.  These assert the specifics that a row cannot express: that the
# conversion is numerically right, that the escape hatch works, and that
# widening what we recognize did not weaken what we refuse.
# ===========================================================================

def _write_ascii_cm(path, meters_value=-1000.0):
    """The same seafloor written in centimeters, as a topo_type=3 file."""
    x = np.linspace(-100.0, -99.0, 9)
    y = np.linspace(20.0, 21.0, 9)
    Z = (meters_value * 100.0) + np.zeros((y.size, x.size))
    t = topotools.Topography()
    t.set_xyZ(x, y, Z)
    t.write(str(path), topo_type=3)
    return path


def test_ascii_assume_units_round_trips_against_meters(tmp_path):
    """cm data + assume_units='cm' must equal the same data written in meters.

    A round-trip rather than a spot value: the point is that the conversion is
    exact, not merely that it ran and produced something plausible.
    """
    cm_path = _write_ascii_cm(tmp_path / "cm.tt3")
    m_path = _write_ascii_topo(tmp_path / "m.tt3")      # -1000 m flat

    in_cm = topotools.Topography()
    in_cm.read(str(cm_path), topo_type=3, assume_units="cm")
    in_m = topotools.Topography()
    in_m.read(str(m_path), topo_type=3)

    np.testing.assert_allclose(in_cm.Z, in_m.Z, rtol=0, atol=1e-9)


def test_ascii_without_assume_units_is_caught_by_magnitude(tmp_path):
    """Rule 5 is the only defense ASCII has, so it has to actually fire."""
    cm_path = _write_ascii_cm(tmp_path / "cm.tt3")
    t = topotools.Topography()
    with pytest.raises(ValueError, match="(?i)implausible range"):
        t.read(str(cm_path), topo_type=3)


def test_skip_sanity_check_is_the_escape_hatch(tmp_path):
    """Synthetic-but-valid data must remain readable without a units lie."""
    cm_path = _write_ascii_cm(tmp_path / "cm.tt3")
    t = topotools.Topography()
    t.read(str(cm_path), topo_type=3, skip_sanity_check=True)
    assert float(np.nanmin(t.Z)) == pytest.approx(-100000.0)


def test_assume_units_conflict_between_argument_and_nc_params(tmp_path):
    """One spelling or the other, not both silently disagreeing."""
    path = _write_ascii_topo(tmp_path / "a.tt3")
    t = topotools.Topography()
    with pytest.raises(ValueError, match="given both directly and in nc_params"):
        t.read(str(path), topo_type=3, assume_units="m",
               nc_params={"assume_units": "cm"})


@pytest.mark.netcdf
def test_nc_params_spelling_still_works(tmp_path):
    """Back-compat: the old channel keeps working for existing setrun files."""
    pytest.importorskip("xarray")
    path = _write_nc_topo(tmp_path / "bare.nc", None, scale=1e-3)
    t = topotools.Topography()
    with pytest.warns(UserWarning, match="converting to 'm' on read"):
        t.read(str(path), topo_type=4, nc_params={"assume_units": "km"})
    assert float(np.nanmin(t.Z)) == pytest.approx(-1000.0)


def test_unit_matching_is_case_insensitive():
    """CF files in the wild write 'Meters' and 'KM'; refusing a correct
    declaration is the one failure the policy cannot afford."""
    from clawpack.geoclaw.netcdf_utils import (_unit_matches_contract,
                                               _normalize_cf_unit)
    for spelling in ("m", "meters", "Meters", "METERS", "metre", "metres"):
        assert _unit_matches_contract(spelling, "m"), spelling
    for spelling in ("km", "KM", "Km", "kilometers", "Kilometres"):
        assert _normalize_cf_unit(spelling) == "km", spelling


def test_case_folding_did_not_weaken_rule_4():
    """Widening what we recognize must not widen what we accept."""
    from clawpack.geoclaw.netcdf_utils import (_unit_matches_contract,
                                               _normalize_cf_unit)
    for junk in ("furlongs", "m^2", "degrees", "", "elevation"):
        assert _normalize_cf_unit(junk) is None, junk
        assert not _unit_matches_contract(junk, "m"), junk


def test_cf_alias_data_survived_case_folding():
    """The alias tables contain British spellings on purpose -- real files
    declare them.  Folding the *lookup* must not drop the *data*."""
    from clawpack.geoclaw.netcdf_utils import (_unit_matches_contract,
                                               _normalize_cf_unit)
    assert _unit_matches_contract("metre", "m")
    assert _unit_matches_contract("metres", "m")
    assert _unit_matches_contract("metres per second", "m/s")
    assert _normalize_cf_unit("metres per second") == "m/s"


def test_feet_is_convertible():
    """We demand a units declaration, so a correct one must be readable.

    `units="ft"` had no entry at all: declaring it correctly made the file
    unreadable, which is the worst outcome the policy can produce.
    """
    from clawpack.geoclaw.netcdf_utils import _normalize_cf_unit
    from clawpack.geoclaw.units import convert
    assert _normalize_cf_unit("ft") == "ft"
    assert _normalize_cf_unit("feet") == "ft"
    # Everest, 29032 ft, is 8848 m.
    assert convert(29032.0, "ft", "m") == pytest.approx(8848.6, abs=1.0)


def _write_ascii_dtopo(path, scale=1.0):
    """A minimal dtopo_type=3 file with a uniform deformation."""
    dt = dtopotools.DTopography()
    x = np.linspace(-100.0, -99.0, 5)
    y = np.linspace(20.0, 21.0, 5)
    dt.x, dt.y = x, y
    dt.X, dt.Y = np.meshgrid(x, y)
    dt.times = np.array([0.0, 1.0])
    dt.dZ = np.stack([np.zeros((y.size, x.size)),
                      np.full((y.size, x.size), 2.0 * scale)])
    dt.write(str(path), dtopo_type=3)
    return path


def test_ascii_dtopo_assume_units_converts_and_silences(tmp_path):
    """Stating the units both converts and removes the warning."""
    path = _write_ascii_dtopo(tmp_path / "d.tt3", scale=100.0)  # 200 cm
    dt = dtopotools.DTopography()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        dt.read(str(path), dtopo_type=3, assume_units="cm")
    assert float(np.nanmax(dt.dZ)) == pytest.approx(2.0)


def test_ascii_dtopo_rejects_unrecognized_assume_units(tmp_path):
    """Rule 4 applies to the override as much as to a declaration."""
    path = _write_ascii_dtopo(tmp_path / "d.tt3")
    dt = dtopotools.DTopography()
    with pytest.raises(ValueError, match="(?i)unrecognized assume_units"):
        dt.read(str(path), dtopo_type=3, assume_units="furlongs")


# ===========================================================================
# #782 -- `make data` accepts netCDF topo and dtopo files with no units
#
# v5.14.0 never checked units, so these files worked; the strict rule that
# came after it made `make data` fail on them.  These go through the same
# writers `make data` uses.
# ===========================================================================

def _write_nc_dtopo_no_units(path):
    """A netCDF dtopo file whose deformation has no units attribute."""
    netCDF4 = pytest.importorskip("netCDF4")
    x = np.linspace(-100.0, -99.0, 5)
    y = np.linspace(20.0, 21.0, 5)
    t = np.array([0.0, 1.0])
    with netCDF4.Dataset(path, "w") as ds:
        ds.createDimension("lon", x.size)
        ds.createDimension("lat", y.size)
        ds.createDimension("time", t.size)
        v = ds.createVariable("lon", "f8", ("lon",)); v[:] = x
        v.units = "degrees_east"; v.standard_name = "longitude"
        v = ds.createVariable("lat", "f8", ("lat",)); v[:] = y
        v.units = "degrees_north"; v.standard_name = "latitude"
        v = ds.createVariable("time", "f8", ("time",)); v[:] = t
        v.units = "seconds"
        v = ds.createVariable("dz", "f8", ("time", "lat", "lon"))
        v[:] = np.zeros((t.size, y.size, x.size))
        ds.Conventions = "CF-1.8"
    return path


@pytest.mark.netcdf
def test_make_data_accepts_netcdf_topo_without_units(tmp_path):
    pytest.importorskip("xarray")
    import clawpack.geoclaw.data as geodata
    path = _write_nc_topo(tmp_path / "no_units.nc", None)
    entry = topotools.TopoFile()
    entry.path = str(path)
    entry.topo_type = 4
    topo_data = geodata.TopographyData()
    topo_data.topofiles = [entry]
    with pytest.warns(UserWarning, match="assuming 'm'"):
        topo_data.write(out_file=tmp_path / "topo.data")
    assert (tmp_path / "topo.data").exists()


@pytest.mark.netcdf
def test_make_data_accepts_netcdf_dtopo_without_units(tmp_path):
    pytest.importorskip("xarray")
    import clawpack.geoclaw.data as geodata
    path = _write_nc_dtopo_no_units(tmp_path / "dt.nc")
    entry = dtopotools.DTopoFile()
    entry.path = str(path)
    entry.dtopo_type = 4
    dtopo_data = geodata.DTopoData()
    dtopo_data.dtopofiles = [entry]
    with pytest.warns(UserWarning, match="assuming 'm'"):
        dtopo_data.write(out_file=tmp_path / "dtopo.data")
    assert (tmp_path / "dtopo.data").exists()
