#!/usr/bin/env python
# encoding: utf-8
"""Met forcing gets the same input checks as ``TopoFile``/``DTopoFile``.

Roadmap §2.9 (``dev/design/topo_input_roadmap.md``).  ``GriddedMetForcing``
refuses names that are not its settings and checks ``crop_extent`` and the
shifts when they are set, with the same rules ``InputRecipe`` applies.
``Storm`` forwards these settings to ``GriddedMetForcing``, so the values are
checked there too; on ``Storm`` itself only a name that looks like a typo of a
setting is refused, since it is the public compatibility wrapper and user code
may attach its own attributes.
"""

import pytest

from clawpack.geoclaw.met.gridded import GriddedMetForcing
from clawpack.geoclaw.met.storm import Storm

pytestmark = pytest.mark.python


# ---------------------------------------------------------------------------
# Names
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["crop_exent", "x_shfit", "ramp_widht",
                                  "some_new_name"])
def test_gridded_refuses_unknown_names(name):
    g = GriddedMetForcing()
    with pytest.raises(AttributeError):
        setattr(g, name, 1.0)


@pytest.mark.parametrize("typo, setting", [("crop_exent", "crop_extent"),
                                           ("x_shfit", "x_shift"),
                                           ("ramp_widht", "ramp_width"),
                                           ("storm_time_scal",
                                            "storm_time_scale")])
def test_storm_refuses_a_typo_of_a_setting(typo, setting):
    s = Storm()
    with pytest.raises(AttributeError, match=setting):
        setattr(s, typo, 1.0)


def test_storm_still_accepts_its_own_new_attributes():
    """Storm is public; a name unlike any setting can still be attached."""
    s = Storm()
    s.landfall_note = "2345 UTC"
    assert s.landfall_note == "2345 UTC"


def test_gridded_known_settings_still_set():
    g = GriddedMetForcing()
    g.ramp_width = 0.5
    g.storm_time_scale = 2.0
    g.scaling = [1.1, 0.9]
    g.met_x_name = "lon"
    assert (g.ramp_width, g.storm_time_scale, g.met_x_name) == (0.5, 2.0,
                                                                "lon")


# ---------------------------------------------------------------------------
# crop_extent
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("make", [GriddedMetForcing, Storm],
                         ids=["gridded", "storm"])
def test_crop_extent_is_stored_as_floats(make):
    obj = make()
    obj.crop_extent = (-95, -85, 25, 31)
    assert obj.crop_extent == [-95.0, -85.0, 25.0, 31.0]
    obj.crop_extent = None
    assert obj.crop_extent is None


@pytest.mark.parametrize("make", [GriddedMetForcing, Storm],
                         ids=["gridded", "storm"])
@pytest.mark.parametrize("crop, match", [
    ([-85.0, -95.0, 25.0, 31.0], "descending in longitude"),
    ([-95.0, -85.0, 31.0, 25.0], "y1 must be less than y2"),
    ([-95.0, -85.0, 25.0], "4 finite numbers"),
    ([-95.0, -85.0, 25.0, float("nan")], "4 finite numbers"),
    ("all", "4 numbers"),
])
def test_bad_crop_extent_raises_when_set(make, crop, match):
    obj = make()
    with pytest.raises(ValueError, match=match):
        obj.crop_extent = crop


def test_met_crop_message_does_not_promise_a_seam_split():
    """Topo and dtopo split a crop across the antimeridian; met does not, so
    its message must not say it will."""
    g = GriddedMetForcing()
    with pytest.raises(ValueError) as err:
        g.crop_extent = [170.0, -170.0, -10.0, 10.0]
    assert "split across the seam" not in str(err.value)


# ---------------------------------------------------------------------------
# Shifts
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("make", [GriddedMetForcing, Storm],
                         ids=["gridded", "storm"])
@pytest.mark.parametrize("name", ["x_shift", "y_shift"])
def test_shift_is_a_float(make, name):
    obj = make()
    setattr(obj, name, 1)
    assert getattr(obj, name) == 1.0
    assert isinstance(getattr(obj, name), float)
    with pytest.raises((TypeError, ValueError)):
        setattr(obj, name, "east")


# ---------------------------------------------------------------------------
# Reading a storm file goes through the same checks
# ---------------------------------------------------------------------------

def test_read_data_no_crop_sentinel_is_none(tmp_path):
    import numpy as np
    g = GriddedMetForcing()
    g.file_format = "owi"
    g.file_paths = [tmp_path / "a.PRE", tmp_path / "a.WIN"]
    g.time_offset = np.datetime64("2012-08-29T00:00")
    g.write_data(tmp_path / "s.storm")
    back = GriddedMetForcing.read_data(tmp_path / "s.storm")
    assert back.crop_extent is None
    assert back.x_shift == 0.0 and isinstance(back.x_shift, float)
