"""Tests of the clearance free space, independent of the survey data."""

import json

import numpy as np
import pytest

from src.clearance_free_space import (
    LIFTABLE, NOMINAL, OUTSIDE, UNKNOWN, UNREACHABLE, BoxEnvelope, Margins,
    classify, clearance_floor, critical_slope, feasibility_over_headings,
    footprint_offsets, max_range_from_beam, max_range_from_pixel, required_lift,
)

ROV = BoxEnvelope(4.0, 2.5, 0.5)
ONE_METRE = Margins(1.0, 1.0)


def plane(shape, cell, slope, upslope):
    """North-up plane; `upslope` is counterclockwise from East."""
    rows, cols = np.indices(shape)
    east, north = cols * cell, -rows * cell
    return np.tan(slope) * (east * np.cos(upslope) + north * np.sin(upslope))


def test_flat_seabed_floor_is_box_bottom_plus_vertical_margin():
    z = np.full((60, 60), -1200.0)
    floor, known = clearance_floor(z, np.ones_like(z, bool), 0.5, ROV, ONE_METRE, 0.3)
    assert known[30, 30] and not known[0, 0]
    assert floor[known] == pytest.approx(-1200.0 + 0.5 + 1.0)
    assert np.all(required_lift(floor, z, 3.0)[known] == 0)
    assert np.all(np.isnan(floor[~known]))


@pytest.mark.parametrize("delta_deg", [0.0, 37.0, 90.0])
@pytest.mark.parametrize("heading_deg", [0.0, 25.0, 120.0])
def test_lift_on_a_plane_brackets_the_closed_form(delta_deg, heading_deg):
    cell, slope = 0.25, np.radians(32.0)
    heading = np.radians(heading_deg)
    upslope = heading + np.radians(delta_deg)
    z = plane((121, 121), cell, slope, upslope)
    valid = np.ones_like(z, bool)
    a, b = 3.0, 2.25
    rise = np.tan(slope) * (a * abs(np.cos(np.radians(delta_deg))) + b * abs(np.sin(np.radians(delta_deg))))
    exact = max(0.0, rise - (3.0 - 0.5 - 1.0))
    lifts = {}
    for support in ("nodal", "bilinear"):
        floor, known = clearance_floor(z, valid, cell, ROV, ONE_METRE, heading, support)
        assert known[60, 60]
        lifts[support] = required_lift(floor, z, 3.0)[60, 60]
    slack = np.tan(slope) * cell * 2 * np.sqrt(2)
    assert lifts["nodal"] <= exact + 1e-9
    assert lifts["bilinear"] >= exact - 1e-9
    assert lifts["bilinear"] - lifts["nodal"] <= slack


@pytest.mark.parametrize("delta_deg", [0.0, 50.0, 90.0])
def test_critical_slope_separates_clear_from_violating_planes(delta_deg):
    delta = np.radians(delta_deg)
    limit = critical_slope(ROV, ONE_METRE, 3.0, delta)
    cell = 0.1
    for slope, clear in ((limit - np.radians(1.5), True), (limit + np.radians(1.5), False)):
        z = plane((161, 161), cell, slope, delta)
        floor, known = clearance_floor(z, np.ones_like(z, bool), cell, ROV, ONE_METRE, 0.0)
        assert known[80, 80]
        assert bool(required_lift(floor, z, 3.0)[80, 80] == 0) is clear


def test_critical_slope_reference_values():
    assert np.degrees(critical_slope(ROV, ONE_METRE, 3.0, 0.0)) == pytest.approx(26.565, abs=1e-3)
    assert np.degrees(critical_slope(ROV, ONE_METRE, 3.0, np.pi / 2)) == pytest.approx(33.690, abs=1e-3)
    worst = np.arctan2(2.25, 3.0)
    assert np.degrees(critical_slope(ROV, ONE_METRE, 3.0, worst)) == pytest.approx(21.801, abs=1e-3)
    assert critical_slope(ROV, Margins(1.0, 3.0), 3.0, 0.0) == 0.0


def test_offset_box_raises_the_floor_on_the_correct_side_of_a_spike():
    # Box extends 4 m ahead of the sensor and none behind; sensor heads East.
    box = BoxEnvelope(4.0, 1.0, 0.0, forward=2.0)
    z = np.zeros((41, 41))
    z[20, 20] = 5.0
    floor, known = clearance_floor(z, np.ones_like(z, bool), 1.0, box, Margins(0.0, 0.0), 0.0, "nodal")
    assert floor[20, 17] == 5.0          # sensor 3 m west: spike under the nose
    assert floor[20, 23] == 0.0          # sensor 3 m east: spike behind the box
    north = clearance_floor(z, np.ones_like(z, bool), 1.0, box, Margins(0.0, 0.0), np.pi / 2, "nodal")[0]
    assert north[23, 20] == 5.0          # heading North, sensor 3 m south (row index grows southward)
    assert north[17, 20] == 0.0


def test_starboard_offset_is_to_the_right_of_forward():
    box = BoxEnvelope(1.0, 4.0, 0.0, starboard=2.0)
    z = np.zeros((41, 41))
    z[20, 20] = 5.0
    floor = clearance_floor(z, np.ones_like(z, bool), 1.0, box, Margins(0.0, 0.0), 0.0, "nodal")[0]
    assert floor[17, 20] == 5.0          # heading East, starboard is South: sensor 3 m north of spike
    assert floor[23, 20] == 0.0


def test_matches_brute_force_on_rough_terrain():
    rng = np.random.default_rng(7)
    cell = 0.5
    z = rng.normal(0, 1.0, (50, 60))
    heading = np.radians(40.0)
    margins = Margins(0.5, 0.25)
    floor, known = clearance_floor(z, np.ones_like(z, bool), cell, ROV, margins, heading, "nodal")
    rows, cols = np.indices(z.shape)
    east, north = cols * cell, -rows * cell
    for r, c in ((25, 30), (20, 12), (31, 44)):
        dx, dy = east - east[r, c], north - north[r, c]
        u = dx * np.cos(heading) + dy * np.sin(heading)
        v = -dx * np.sin(heading) + dy * np.cos(heading)
        under = (np.abs(u) <= 2.5 + 1e-9) & (np.abs(v) <= 1.75 + 1e-9)
        assert known[r, c]
        assert floor[r, c] == pytest.approx(z[under].max() + 0.5 + 0.25)


def test_missing_support_is_unknown_not_clear():
    z = np.zeros((60, 60))
    valid = np.ones_like(z, bool)
    valid[30, 30] = False
    z[30, 30] = np.nan
    floor, known = clearance_floor(z, valid, 0.5, ROV, ONE_METRE, 0.0, "nodal")
    assert not known[30, 30]
    assert not known[30, 35] and not known[33, 30]     # hole under the inflated box
    assert known[30, 38] and known[36, 30]             # hole outside 3 m x 2.25 m half-extents
    classes = classify(required_lift(floor, z, 3.0), known, valid, 3.0, 3.67)
    assert classes[30, 30] == OUTSIDE and classes[30, 35] == UNKNOWN and classes[30, 38] == NOMINAL


def test_larger_margins_never_lower_the_floor():
    rng = np.random.default_rng(3)
    z = rng.normal(0, 0.8, (60, 60))
    valid = np.ones_like(z, bool)
    small, k_small = clearance_floor(z, valid, 0.5, ROV, Margins(0.5, 0.5), 0.7)
    large, k_large = clearance_floor(z, valid, 0.5, ROV, Margins(1.0, 1.0), 0.7)
    assert np.all(k_small[k_large])
    assert np.all(large[k_large] >= small[k_large] + 0.5 - 1e-12)


def test_centred_box_is_unchanged_by_reversing_heading():
    rng = np.random.default_rng(5)
    z = rng.normal(0, 1.0, (50, 50))
    valid = np.ones_like(z, bool)
    first = clearance_floor(z, valid, 0.5, ROV, ONE_METRE, 0.4)
    second = clearance_floor(z, valid, 0.5, ROV, ONE_METRE, 0.4 + np.pi)
    assert np.array_equal(first[1], second[1])
    assert np.allclose(first[0], second[0], equal_nan=True)


def test_bilinear_support_contains_nodal_support():
    for heading in np.radians([0, 20, 45, 90, 133]):
        nodal = footprint_offsets(ROV, ONE_METRE, heading, 0.5, "nodal")
        bilinear = footprint_offsets(ROV, ONE_METRE, heading, 0.5, "bilinear")
        pad = (bilinear.shape[0] - nodal.shape[0]) // 2
        assert np.all(bilinear[np.pad(nodal, pad)])
        assert bilinear.sum() > nodal.sum()
    aligned = footprint_offsets(ROV, Margins(0.0, 0.0), 0.0, 0.5, "nodal")
    assert aligned.sum() == 9 * 5          # 4.0 x 2.5 m box on 0.5 m nodes: 9 along, 5 across


def test_classes_follow_the_range_ceiling():
    lift = np.array([0.0, 0.5, 0.67, 0.68, 2.0, np.nan])
    known = np.array([True, True, True, True, True, False])
    valid = np.ones(6, bool)
    classes = classify(lift, known, valid, 3.0, 3.67)
    assert list(classes) == [NOMINAL, LIFTABLE, LIFTABLE, UNREACHABLE, UNREACHABLE, UNKNOWN]
    with pytest.raises(ValueError):
        classify(lift, known, valid, 3.0, 2.0)


def test_range_ceilings():
    assert max_range_from_pixel(0.01, 3, 0.002724, 3.0) == pytest.approx(3.671, abs=1e-3)
    assert max_range_from_beam(0.10, 0.05, 1.0, 0.5) == pytest.approx(5.729, abs=1e-3)


def test_feasibility_summary_on_a_mound():
    cell = 0.5
    rows, cols = np.indices((120, 120))
    r = np.hypot((cols - 60) * cell, (rows - 60) * cell)
    z = 6.0 * np.clip(1 - (r / 6.0) ** 2, 0, None) ** 2
    valid = np.ones_like(z, bool)
    result = feasibility_over_headings(z, valid, cell, ROV, ONE_METRE, 3.0, 3.67,
                                       np.radians([0, 45, 90, 135]))
    assert result["valid_cells"] == z.size
    for row in result["headings"]:
        total = sum(row[f"{name}_of_valid"] for name in
                    ("nominal", "liftable", "unreachable_overhead", "unknown"))
        assert total == pytest.approx(1.0)
        assert row["unreachable_overhead_of_valid"] > 0
    best = result["best_classes"]
    assert best[60, 60] == NOMINAL                      # over the summit the box is clear
    assert best[60, 60 + int(5.0 / cell)] == UNREACHABLE  # on the flank it is not, at any heading
    assert best[60, 100] == NOMINAL
    fixed = result["headings"][result["best_fixed_heading_index"]]
    assert result["per_cell_best_heading"]["nominal_of_valid"] >= fixed["nominal_of_valid"]


def test_envelope_from_equipment_file(tmp_path):
    path = tmp_path / "box.json"
    path.write_text(json.dumps({
        "kind": "planning_box_envelope", "shape": "box",
        "center_m": {"value": [0, 0, -1.0]}, "size_xyz_m": {"value": [4.0, 2.5, 3.0]}}))
    assert BoxEnvelope.from_equipment_json(path) == BoxEnvelope(4.0, 2.5, 0.5, 0.0, 0.0)
    path.write_text(json.dumps({"kind": "other"}))
    with pytest.raises(ValueError):
        BoxEnvelope.from_equipment_json(path)
    with pytest.raises(ValueError):
        Margins(-0.1, 0.5)
