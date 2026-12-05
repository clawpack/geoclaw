"""
Tests for DTopoInspector.

Covers: deformation-variable discovery (by name, by unique 3-D fallback,
ambiguity error), time-axis handling (scale, offset and t = 0 rule,
uniform-spacing validation, missing time axis),
the time-slowest-dimension requirement, the fill-value warning, and the
descriptor writer output.
"""
import io
import warnings

import numpy as np
import pytest
import xarray as xr

from clawpack.geoclaw.netcdf_utils import (
    DTopoInspector,
    DTopoMetadata,
    DescriptorWriter,
)

pytestmark = [pytest.mark.python, pytest.mark.netcdf]


def make_dtopo_dataset(times=None, var_name="dz", dims=("time", "lat", "lon"),
                       nlat=6, nlon=5, units="meters"):
    """Build a small in-memory dtopo dataset with deterministic values.

    The deformation variable declares ``units`` (meters by default); the
    dtopo inspector requires a units attribute on the NetCDF read path.
    """
    if times is None:
        times = np.array([0.0, 0.5, 1.0])
    coords = {
        "time": np.asarray(times),
        "lat": np.linspace(0.0, 1.0, nlat),
        "lon": np.linspace(0.0, 2.0, nlon),
    }
    sizes = {"time": len(coords["time"]), "lat": nlat, "lon": nlon}
    shape = [sizes[d] for d in dims]
    data = np.arange(np.prod(shape), dtype=float).reshape(shape)
    attrs = {"units": units} if units else {}
    return xr.Dataset({var_name: (list(dims), data, attrs)},
                      coords={d: coords[d] for d in dims})


def write_dataset(ds, path, var_name="dz"):
    ds.to_netcdf(path, encoding={var_name: {"_FillValue": None}})
    return path


def test_inspect_dtopo_basics(tmp_path):
    path = write_dataset(make_dtopo_dataset(), tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()

    assert isinstance(meta, DTopoMetadata)
    assert meta.var_name == "dz"
    assert meta.x_name == "lon"
    assert meta.y_name == "lat"
    assert meta.time_name == "time"
    assert meta.dim_order == ["time", "y", "x"]
    assert np.isclose(meta.t0, 0.0)
    assert np.isclose(meta.dt, 0.5)
    assert meta.mt == 3


def test_var_discovery_unique_3d_fallback(tmp_path):
    """A 3-D variable with a non-standard name is found when unique."""
    ds = make_dtopo_dataset(var_name="seafloor_motion")
    path = write_dataset(ds, tmp_path / "dt.nc", var_name="seafloor_motion")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()
    assert meta.var_name == "seafloor_motion"


def test_var_discovery_ambiguous_raises(tmp_path):
    """Two unrecognized 3-D variables cannot be disambiguated."""
    ds = make_dtopo_dataset(var_name="motion_a")
    ds["motion_b"] = ds["motion_a"].copy()
    path = write_dataset(ds, tmp_path / "dt.nc", var_name="motion_a")
    with DTopoInspector(path) as insp:
        with pytest.raises(ValueError, match="var_name"):
            insp.inspect_dtopo()


def test_nonuniform_time_raises(tmp_path):
    ds = make_dtopo_dataset(times=[0.0, 0.5, 2.0])
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        with pytest.raises(ValueError, match="uniform"):
            insp.inspect_dtopo()


def test_time_not_slowest_raises(tmp_path):
    ds = make_dtopo_dataset(dims=("lat", "time", "lon"))
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        with pytest.raises(ValueError, match="slowest"):
            insp.inspect_dtopo()


def test_missing_time_axis_raises(tmp_path):
    ds = make_dtopo_dataset()
    ds = ds.isel(time=0).drop_vars("time")   # 2-D variable, no time coord
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path, var_name="dz") as insp:
        with pytest.raises(ValueError, match="time"):
            insp.inspect_dtopo()


def _datetime_dataset(raw, units, marker=None):
    """dtopo dataset whose time axis is stored as *raw* in *units* (a CF
    "<unit> since <date>" string), optionally with the
    geoclaw_time_reference attribute that DTopography.write adds."""
    ds = make_dtopo_dataset(times=np.asarray(raw, dtype=float))
    ds["time"].attrs["units"] = units
    if marker is not None:
        ds["time"].attrs["geoclaw_time_reference"] = marker
    return ds


def test_third_party_datetime_axis_starts_at_first_time(tmp_path):
    """With no time_reference and no GeoClaw marker, t = 0 is the first time
    in the file.  This used to raise ("pass time_reference"), which also
    broke make data for every datetime-axis file."""
    ds = _datetime_dataset([20760.0, 20790.0, 20820.0],
                           "seconds since 2011-03-11T00:00:00")
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()
    assert meta.time_units == "seconds since 2011-03-11T00:00:00"
    assert meta.time_scale == 1.0
    assert meta.time_offset is None        # Fortran applies the default
    assert np.isclose(meta.t0, 0.0)
    assert np.isclose(meta.dt, 30.0)
    assert meta.mt == 3


def test_explicit_time_reference_sets_the_offset(tmp_path):
    """offset = file reference date - time_reference, in seconds."""
    ds = _datetime_dataset([20760.0, 20790.0, 20820.0],
                           "seconds since 2011-03-11T00:00:00")
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path,
                        time_reference="2011-03-11T05:45:00") as insp:
        meta = insp.inspect_dtopo()
    assert meta.time_offset == -20700.0
    assert np.isclose(meta.t0, 60.0)
    assert np.isclose(meta.dt, 30.0)


def test_geoclaw_marker_puts_t0_at_the_reference_date(tmp_path):
    """A file written by DTopography.write(time_reference=...) carries
    geoclaw_time_reference, so its times are kept as written, even when the
    first is not 0."""
    ds = _datetime_dataset([30.0, 60.0, 90.0],
                           "seconds since 2011-03-11T05:46:00",
                           marker="2011-03-11T05:46:00")
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()
    assert meta.time_offset is None
    assert np.isclose(meta.t0, 30.0)


def test_geoclaw_marker_must_match_the_units_date(tmp_path):
    ds = _datetime_dataset([30.0, 60.0, 90.0],
                           "seconds since 2011-03-11T05:46:00",
                           marker="2011-03-11T06:00:00")
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        with pytest.raises(ValueError, match="geoclaw_time_reference"):
            insp.inspect_dtopo()


def test_time_reference_with_a_duration_axis_raises(tmp_path):
    """A duration axis has no date for time_reference to refer to."""
    ds = make_dtopo_dataset(times=[0.0, 1.0, 2.0])
    ds["time"].attrs["units"] = "hours"
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path,
                        time_reference="2011-03-11T05:46:00") as insp:
        with pytest.raises(ValueError, match="time_reference"):
            insp.inspect_dtopo()


def test_hours_since_axis_scales_and_starts_at_first_time(tmp_path):
    ds = _datetime_dataset([6.0, 6.5, 7.0], "hours since 2011-03-11")
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()
    assert meta.time_scale == 3600.0
    assert np.isclose(meta.t0, 0.0)
    assert np.isclose(meta.dt, 1800.0)


def test_timedelta_time_axis_converts_correctly(tmp_path):
    """Regression test: a time coordinate xarray decodes to timedelta64 must
    convert to seconds via true unit conversion, not have its raw tick count
    reinterpreted as a plain float.

    Some xarray versions decode a bare duration-style ``units`` attribute
    (e.g. ``"seconds"``, as ``DTopography._write_netcdf`` writes) into
    ``timedelta64[ns]`` even though the on-disk data is a plain float.  Prior
    to this fix, ``_compute_time_axis`` fell through to
    ``np.asarray(tvals, dtype=float)`` for anything that wasn't
    ``datetime64``, which reinterprets the underlying nanosecond tick count
    as if it were already in seconds -- e.g. t=1 second (1e9 ns) read back
    as t=1e9 "seconds".  That is exactly the billion-fold inflation reported
    against the chile2010 example, where ``dt_max_dtopo`` never triggered
    because ``tfdtopo`` looked a billion seconds in the future.
    """
    ds = write_dataset(make_dtopo_dataset(times=[0.0, 0.5, 1.0]),
                       tmp_path / "dt.nc")
    with DTopoInspector(ds) as insp:
        # Simulate the timedelta64-decoded scenario directly, since whether
        # this happens at xr.open_dataset() time is xarray-version-dependent.
        insp.ds = insp.ds.assign_coords(
            time=(np.array([0.0, 0.5, 1.0]) * 1e9).astype("timedelta64[ns]"))
        times = insp._compute_time_axis("time")

    assert np.isclose(times["t0"], 0.0)
    assert np.isclose(times["dt"], 0.5)
    assert times["mt"] == 3


def test_single_time_gives_zero_dt(tmp_path):
    ds = make_dtopo_dataset(times=[7.0])
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()
    assert np.isclose(meta.t0, 7.0)
    assert meta.dt == 0.0
    assert meta.mt == 1


def test_fill_value_warns(tmp_path):
    ds = make_dtopo_dataset()
    path = tmp_path / "dt.nc"
    ds.to_netcdf(path)   # default encoding declares a NaN _FillValue
    with DTopoInspector(path) as insp:
        with pytest.warns(UserWarning, match="fill"):
            insp.inspect_dtopo()


@pytest.mark.parametrize("cf_unit,factor", [
    ("seconds", 1.0), ("minutes", 60.0), ("hours", 3600.0), ("days", 86400.0),
])
def test_numeric_time_units_scaled_to_seconds(tmp_path, cf_unit, factor):
    """A bare numeric time axis is scaled to seconds using its units attribute,
    not assumed to already be seconds (regression for the finding that a
    'hours'/'minutes' axis was read too fast)."""
    ds = make_dtopo_dataset(times=[0.0, 1.0, 2.0])
    ds["time"].attrs["units"] = cf_unit
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()
    assert np.isclose(meta.t0, 0.0)
    assert np.isclose(meta.dt, 1.0 * factor)
    assert meta.time_units == cf_unit
    assert meta.time_scale == factor
    assert meta.time_offset is None


def test_numeric_time_unrecognized_units_raise(tmp_path):
    """An unrecognized time-units string is rejected, never assumed seconds."""
    ds = make_dtopo_dataset(times=[0.0, 1.0, 2.0])
    ds["time"].attrs["units"] = "fortnights"
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        with pytest.raises(ValueError, match="[Uu]nrecognized time units"):
            insp.inspect_dtopo()


def test_open_nonstandard_extension(tmp_path):
    """A valid NetCDF file with a non-NetCDF extension (e.g. '.dtt3') still
    opens: the inspector selects an explicit engine rather than relying on
    xarray's extension-based backend guessing."""
    ds = make_dtopo_dataset()
    path = write_dataset(ds, tmp_path / "quake.dtt3")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()
    assert meta.mt == 3


def test_descriptor_writer_output(tmp_path):
    path = write_dataset(make_dtopo_dataset(), tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        meta = insp.inspect_dtopo()

    buf = io.StringIO()
    DescriptorWriter.write_dtopo_descriptor(buf, meta)
    text = buf.getvalue()

    # Fixed keyed lines, in the order Fortran reads them (§2.8 PR B); the
    # entry's lon_wrap_offset is a settings line, not part of the descriptor.
    keys = [line.rpartition("=:")[2].split()[0] for line in text.splitlines()]
    assert keys == ["nc_var_name", "nc_x_name", "nc_y_name", "nc_time_name",
                    "nc_units", "nc_scale_factor", "nc_time_units",
                    "nc_time_scale", "nc_time_offset"]
    values = {line.rpartition("=:")[2].split()[0]:
              line.rpartition("=:")[0].strip() for line in text.splitlines()}
    assert values["nc_units"] == "'meters'"
    # This dataset's time variable has no units attribute (seconds assumed).
    assert values["nc_time_units"] == "None"
    assert float(values["nc_time_scale"]) == 1.0
    assert values["nc_time_offset"] == "None"


def test_descriptor_writes_an_explicit_offset(tmp_path):
    ds = _datetime_dataset([20760.0, 20790.0],
                           "seconds since 2011-03-11T00:00:00")
    path = write_dataset(ds, tmp_path / "dt.nc")
    with DTopoInspector(path,
                        time_reference="2011-03-11T05:46:00") as insp:
        meta = insp.inspect_dtopo()
    buf = io.StringIO()
    DescriptorWriter.write_dtopo_descriptor(buf, meta)
    values = {line.rpartition("=:")[2].split()[0]:
              line.rpartition("=:")[0].strip()
              for line in buf.getvalue().splitlines()}
    assert float(values["nc_time_offset"]) == -20760.0


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))


# ---------------------------------------------------------------------------
# dtopo_entries: antimeridian wrap-split + coordinate_system gate
# (direct analogue of TopoInspector.topo_entries)
# ---------------------------------------------------------------------------

def _geographic_dtopo(lon_min, lon_max, nlon=37):
    """A positively-geographic dtopo dataset (degree units + longitude name)."""
    lons = np.linspace(lon_min, lon_max, nlon)
    lats = np.linspace(-5.0, 5.0, 5)
    t = np.array([0.0, 60.0])
    dz = np.zeros((2, 5, nlon), dtype=float)
    return xr.Dataset(
        {"dz": (("time", "lat", "lon"), dz, {"units": "m"})},
        coords={
            "lon": ("lon", lons,
                    {"units": "degrees_east", "standard_name": "longitude"}),
            "lat": ("lat", lats,
                    {"units": "degrees_north", "standard_name": "latitude"}),
            "time": ("time", t, {"units": "seconds"}),
        },
    )


def test_dtopo_entries_wrap_split_geographic_run(tmp_path):
    """coordinate_system=2 + a crop crossing -180 splits into two wrap entries."""
    path = write_dataset(_geographic_dtopo(-180.0, 180.0), tmp_path / "dt.nc")
    with DTopoInspector(path, crop_bounds=(-190.0, -170.0, -3.0, 3.0)) as insp:
        entries = insp.dtopo_entries(coordinate_system=2)
    offsets = sorted(meta.lon_wrap_offset for _, _, meta in entries)
    assert offsets == [-360.0, 0.0]
    # Each entry carries file-coordinate crop_bounds for Fortran.
    for _, _, meta in entries:
        assert meta.crop_bounds is not None


def test_dtopo_entries_gate_geographic_file_in_cartesian_run(tmp_path):
    """A geographic dtopo under a Cartesian run (coordinate_system=1) is refused."""
    path = write_dataset(_geographic_dtopo(-180.0, 180.0), tmp_path / "dt.nc")
    with DTopoInspector(path, crop_bounds=(-170.0, -150.0, -3.0, 3.0)) as insp:
        with pytest.raises(ValueError, match="mismatch"):
            insp.dtopo_entries(coordinate_system=1)


def test_dtopo_entries_no_crop_single_entry(tmp_path):
    """No crop -> a single entry with no wrap offset."""
    path = write_dataset(_geographic_dtopo(-180.0, 180.0), tmp_path / "dt.nc")
    with DTopoInspector(path) as insp:
        entries = insp.dtopo_entries(coordinate_system=2)
    assert len(entries) == 1
    assert entries[0][2].lon_wrap_offset == 0.0


def test_write_dtopo_descriptor_omits_crop_bounds(tmp_path):
    """write_dtopo_descriptor does not write crop_bounds, as for topo: a dtopo
    crop belongs on the crop_extent line (dev/design/topo_input_roadmap.md
    §2.8).  The entry still carries its lon_wrap_offset, which is written
    with the entry's settings lines rather than in the descriptor."""
    from clawpack.geoclaw.netcdf_utils import DescriptorWriter
    path = write_dataset(_geographic_dtopo(-180.0, 180.0), tmp_path / "dt.nc")
    with DTopoInspector(path, crop_bounds=(-170.0, -150.0, -3.0, 3.0)) as insp:
        entries = insp.dtopo_entries(coordinate_system=2)
    buf = io.StringIO()
    DescriptorWriter.write_dtopo_descriptor(buf, entries[0][2])
    text = buf.getvalue()
    assert entries[0][2].crop_bounds is not None
    assert "crop_bounds" not in text
    assert "lon_wrap_offset" not in text
    assert entries[0][2].lon_wrap_offset is not None
