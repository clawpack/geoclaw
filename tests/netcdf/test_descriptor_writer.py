"""
Tests for DescriptorWriter.

Covers: topo descriptor round-trip, met descriptor structure, optional
fields omitted when not specified, and crop_bounds never written.
"""
import io
import re

import pytest

from clawpack.geoclaw.netcdf_utils import (
    DescriptorWriter,
    TopoInspector,
    MetInspector,
    TopoMetadata,
    MetMetadata,
    MetVariableInfo,
)

from ._helpers import make_topo_dataset, make_met_dataset

pytestmark = [pytest.mark.python, pytest.mark.netcdf]

_VAR_MAP = {"wind_u": "u10", "wind_v": "v10", "pressure": "msl"}


# ============================================================
# Helpers
# ============================================================

TOPO_DESCRIPTOR_KEYS = ["nc_var_name", "nc_x_name", "nc_y_name",
                        "nc_units", "nc_scale_factor", "nc_fill_value",
                        "nc_fill_action"]


def _parse_topo_descriptor(text: str) -> dict:
    """
    Parse topo descriptor lines (``value =: key``, dev/design/
    topo_input_roadmap.md §2.8) into {key: value}, in order, with quoted
    Fortran strings unquoted.
    """
    from clawpack.geoclaw.data import _parse_str
    result = {}
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        value, _, tail = line.rpartition("=:")
        result[tail.split("#")[0].split()[0]] = _parse_str(value.strip())
    return result


def _parse_met_descriptor(text: str) -> dict:
    """
    Parse a met descriptor written by write_met_descriptor into:
      {
        'file_info': {key: value, ...},
        'variable_info': [ {key: value, ...}, ... ]
      }
    """
    result: dict = {"file_info": {}, "variable_info": []}
    in_file_info = False
    in_var_info = False
    current_var: dict = {}

    for line in text.splitlines():
        stripped = line.strip()
        if stripped == "&file_info":
            in_file_info = True
            in_var_info = False
            continue
        if stripped.startswith("&variable_info"):
            if in_var_info and current_var:
                result["variable_info"].append(current_var)
            in_file_info = False
            in_var_info = True
            current_var = {}
            # variable_info content may be on the same line
            rest = stripped[len("&variable_info"):].strip()
            for kv in re.findall(r'(\w+)=(\S+)', rest):
                current_var[kv[0]] = kv[1]
            continue
        if stripped == "/":
            if in_file_info:
                in_file_info = False
            elif in_var_info:
                if current_var:
                    result["variable_info"].append(current_var)
                current_var = {}
                in_var_info = False
            continue
        if in_file_info and "=" in stripped:
            key, _, value = stripped.partition("=")
            result["file_info"][key.strip()] = value.strip()
        if in_var_info and "=" in stripped:
            for kv in re.findall(r'(\w+)=(\S+)', stripped):
                current_var[kv[0]] = kv[1]

    if in_var_info and current_var:
        result["variable_info"].append(current_var)

    return result


def _get_topo_meta(topo_file_factory, **kwargs) -> TopoMetadata:
    """Build a TopoMetadata via inspection for use in writer tests."""
    import warnings
    path = topo_file_factory(**kwargs)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with TopoInspector(path, var_name="z") as insp:
            return insp.inspect_topo()


def _get_met_meta(met_file_factory, **kwargs) -> MetMetadata:
    """Build a MetMetadata via inspection for use in writer tests."""
    import warnings
    path = met_file_factory(**kwargs)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with MetInspector(path, variable_map=_VAR_MAP) as insp:
            return insp.inspect_met()


# ============================================================
# Topo descriptor
# ============================================================

def test_topo_descriptor_required_keys_present(topo_file_factory):
    """
    write_topo_descriptor emits exactly the fixed keys, in the order Fortran
    reads them: var_name, x_name, y_name, y_increasing, dim_order,
    scale_factor, fill_value, fill_action.
    """
    meta = _get_topo_meta(topo_file_factory)
    buf = io.StringIO()
    DescriptorWriter.write_topo_descriptor(buf, meta)
    parsed = _parse_topo_descriptor(buf.getvalue())

    assert list(parsed) == TOPO_DESCRIPTOR_KEYS
    assert float(parsed["nc_scale_factor"]) == pytest.approx(meta.scale_factor)


def test_topo_descriptor_values_match_metadata(topo_file_factory):
    """
    Values in the topo descriptor text match the TopoMetadata they came from.
    """
    meta = _get_topo_meta(topo_file_factory,
                          lon_min=-10.0, lon_max=10.0,
                          lat_min=-10.0, lat_max=10.0,
                          lat_direction="N_to_S")
    buf = io.StringIO()
    DescriptorWriter.write_topo_descriptor(buf, meta)
    parsed = _parse_topo_descriptor(buf.getvalue())

    assert parsed["nc_var_name"] == meta.var_name
    assert parsed["nc_x_name"] == meta.x_name
    assert parsed["nc_y_name"] == meta.y_name
    # The units attribute exactly as found; Fortran compares it with the
    # file's attribute and stops if the file changed since make data.
    assert parsed["nc_units"] == meta.source_units
    assert parsed["nc_fill_action"] == meta.fill_action


def test_topo_descriptor_fill_value_none_when_absent(topo_file_factory):
    """The fill_value line is always written (fixed set of lines); it is None
    when TopoMetadata.fill_value is None."""
    meta = _get_topo_meta(topo_file_factory)
    # Force fill_value to None in the metadata
    import dataclasses
    meta = dataclasses.replace(meta, fill_value=None)

    buf = io.StringIO()
    DescriptorWriter.write_topo_descriptor(buf, meta)
    parsed = _parse_topo_descriptor(buf.getvalue())

    assert parsed["nc_fill_value"] == "None"


def test_topo_descriptor_fill_value_present_when_set(topo_file_factory):
    """fill_value line IS written when TopoMetadata.fill_value is not None."""
    import dataclasses
    meta = _get_topo_meta(topo_file_factory)
    meta = dataclasses.replace(meta, fill_value=-9999.0)

    buf = io.StringIO()
    DescriptorWriter.write_topo_descriptor(buf, meta)
    parsed = _parse_topo_descriptor(buf.getvalue())

    assert "nc_fill_value" in parsed
    assert float(parsed["nc_fill_value"]) == pytest.approx(-9999.0)


def test_topo_descriptor_crop_bounds_omitted_when_none(topo_file_factory):
    """crop_bounds line is absent when no crop_bounds were specified."""
    meta = _get_topo_meta(topo_file_factory)
    assert meta.crop_bounds is None   # confirm fixture has no crop

    buf = io.StringIO()
    DescriptorWriter.write_topo_descriptor(buf, meta)
    parsed = _parse_topo_descriptor(buf.getvalue())

    assert "crop_bounds" not in parsed


def test_topo_descriptor_crop_bounds_not_written_when_set(topo_file_factory):
    """crop_bounds is not written even when the metadata carries it.

    The crop reaches Fortran only as the entry's crop_extent line; Fortran
    rejects a crop_bounds line as coming from an older topo.data
    (dev/design/topo_input_roadmap.md §2.8)."""
    import dataclasses
    meta = _get_topo_meta(topo_file_factory,
                          lon_min=-10.0, lon_max=10.0,
                          lat_min=-10.0, lat_max=10.0)
    meta = dataclasses.replace(meta, crop_bounds=(-5.0, 5.0, -5.0, 5.0))

    buf = io.StringIO()
    DescriptorWriter.write_topo_descriptor(buf, meta)
    parsed = _parse_topo_descriptor(buf.getvalue())

    assert "crop_bounds" not in parsed


def test_lon_wrap_offset_is_an_entry_line_not_descriptor(topo_file_factory):
    """
    lon_wrap_offset is written with the entry's settings lines, for every
    file type, not in the netCDF descriptor (§2.8 PR B).  A nonzero value
    round-trips, and the old 'lon_wrap' convention key appears nowhere.
    """
    import dataclasses
    from clawpack.geoclaw import topotools
    from clawpack.geoclaw.data import _write_preprocessing_block
    meta = _get_topo_meta(topo_file_factory)
    meta = dataclasses.replace(meta, lon_wrap_offset=-360.0)

    buf = io.StringIO()
    DescriptorWriter.write_topo_descriptor(buf, meta)
    parsed = _parse_topo_descriptor(buf.getvalue())
    assert "lon_wrap_offset" not in parsed
    assert "lon_wrap" not in parsed

    buf = io.StringIO()
    _write_preprocessing_block(buf, topotools.TopoFile("f.nc", 4),
                               meta.lon_wrap_offset)
    entry = _parse_topo_descriptor(buf.getvalue())
    assert float(entry["lon_wrap_offset"]) == pytest.approx(-360.0)
    assert list(entry)[-1] == "lon_wrap_offset"


def test_topo_descriptor_every_line_is_keyed(topo_file_factory):
    """
    Every descriptor line is ``value =: key``; there is no blank-line
    terminator (Fortran reads a fixed number of lines and checks each key).
    """
    meta = _get_topo_meta(topo_file_factory)
    buf = io.StringIO()
    DescriptorWriter.write_topo_descriptor(buf, meta)
    lines = buf.getvalue().splitlines()
    assert len(lines) == len(TOPO_DESCRIPTOR_KEYS)
    assert all("=:" in line for line in lines)


# ============================================================
# Met descriptor
# ============================================================

def test_met_descriptor_file_info_block_present(met_file_factory):
    """write_met_descriptor writes a &file_info block."""
    meta = _get_met_meta(met_file_factory)
    buf = io.StringIO()
    DescriptorWriter.write_met_descriptor(buf, meta)
    parsed = _parse_met_descriptor(buf.getvalue())

    assert parsed["file_info"], "file_info block is missing or empty"


def test_met_descriptor_file_info_required_keys(met_file_factory):
    """
    &file_info block contains all mandatory keys: x_name, y_name,
    time_name, dim_order, lon_wrap, y_increasing, fill_action, time_offset.
    """
    meta = _get_met_meta(met_file_factory)
    buf = io.StringIO()
    DescriptorWriter.write_met_descriptor(buf, meta)
    parsed = _parse_met_descriptor(buf.getvalue())
    fi = parsed["file_info"]

    for key in ("x_name", "y_name", "time_name",
                "dim_order", "lon_wrap", "y_increasing",
                "fill_action", "time_offset"):
        assert key in fi, f"Missing key '{key}' in &file_info block"


def test_met_descriptor_variable_info_blocks_for_all_roles(met_file_factory):
    """
    One &variable_info block is written for each entry in variable_map.
    """
    meta = _get_met_meta(met_file_factory)
    buf = io.StringIO()
    DescriptorWriter.write_met_descriptor(buf, meta)
    parsed = _parse_met_descriptor(buf.getvalue())

    assert len(parsed["variable_info"]) == len(_VAR_MAP), (
        f"Expected {len(_VAR_MAP)} variable_info blocks, "
        f"got {len(parsed['variable_info'])}"
    )


def test_met_descriptor_variable_info_roles_present(met_file_factory):
    """
    Each &variable_info block contains geoclaw_role and var_name.
    """
    meta = _get_met_meta(met_file_factory)
    buf = io.StringIO()
    DescriptorWriter.write_met_descriptor(buf, meta)
    parsed = _parse_met_descriptor(buf.getvalue())

    for block in parsed["variable_info"]:
        assert "var_name" in block, (
            f"variable_info block missing 'var_name': {block}"
        )
        assert "geoclaw_role" in block, (
            f"variable_info block missing 'geoclaw_role': {block}"
        )


def test_met_descriptor_crop_bounds_omitted_when_none(met_file_factory):
    """crop_bounds is absent from &file_info when not specified."""
    meta = _get_met_meta(met_file_factory)
    assert meta.crop_bounds is None

    buf = io.StringIO()
    DescriptorWriter.write_met_descriptor(buf, meta)
    parsed = _parse_met_descriptor(buf.getvalue())

    assert "crop_bounds" not in parsed["file_info"]


def test_met_descriptor_crop_bounds_not_written_when_set(met_file_factory):
    """crop_bounds is not written to &file_info even when set: the met crop
    is the data file's crop_extent line, which is what Fortran reads."""
    import dataclasses
    meta = _get_met_meta(met_file_factory,
                         lon_min=-10.0, lon_max=10.0,
                         lat_min=-10.0, lat_max=10.0)
    meta = dataclasses.replace(meta, crop_bounds=(-5.0, 5.0, -5.0, 5.0))

    buf = io.StringIO()
    DescriptorWriter.write_met_descriptor(buf, meta)
    parsed = _parse_met_descriptor(buf.getvalue())

    assert "crop_bounds" not in parsed["file_info"]


def test_met_descriptor_fill_value_omitted_when_none(met_file_factory):
    """fill_value line is absent from &file_info when MetMetadata.fill_value is None."""
    import dataclasses
    meta = _get_met_meta(met_file_factory)
    meta = dataclasses.replace(meta, fill_value=None)

    buf = io.StringIO()
    DescriptorWriter.write_met_descriptor(buf, meta)
    parsed = _parse_met_descriptor(buf.getvalue())

    assert "fill_value" not in parsed["file_info"]
