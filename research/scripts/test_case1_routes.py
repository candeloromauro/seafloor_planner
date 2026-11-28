"""Geometry regression checks, not operational or acoustic validation."""

import copy
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rasterio.transform import from_origin
from shapely.geometry import box, Polygon, LineString

from case1_route_geometry import (flat_swath, ConnectorFactory, Piece, check_route,
                                 lines_in_polygon, make_route, nominal_union, load_inputs,
                                 transit_domain)
from resolve_case1_initial_pose import Terrain
from case1_route_report import LocalTerrain
from case1_causal_reference import advance, run_reference, reference_at, first_range
from case1_turn_aware import (optimize_closed, tour_cost, compatible, axial_difference,
                             sequence_lines, connection_cost)
from case1_visibility import VisibilityBounds, reachable_envelope

DOCS = Path(__file__).resolve().parents[1]
CONFIG = json.loads((DOCS/"missions/case1_t1_route_study.json").read_text())
sys.path.insert(0, CONFIG["source_repository"])
from src.route_curves import CurvePart


class RouteTests(unittest.TestCase):
    def setUp(self):
        self.profile = json.loads((DOCS/"profiles/rov_lass_multibeam.json").read_text())
        self.mission = json.loads((DOCS/"missions/case1_t1_rov_lass.json").read_text())
        self.affine = from_origin(-20.25, 20.25, .5, .5)
        rr, cc = np.indices((81, 81))
        self.x, self.y = -20+cc*.5, 20-rr*.5
        self.dem = -10+.2*self.x-.1*self.y+.01*self.x*self.y

    def test_nominal_multibeam_sector_not_full_170_degrees(self):
        swath = flat_swath(self.profile, self.mission)
        self.assertTrue(5.6 < swath["full_width_m"] < 5.8)
        self.assertTrue(43 < swath["sector_bounds_deg"][1] < 44)
        self.assertAlmostEqual(swath["nominal_ping_advance_m"], .04)

    def test_inadequate_ping_sampling_rejected(self):
        self.mission["survey"]["nominal_speed_mps"] = .5
        with self.assertRaises(ValueError):
            flat_swath(self.profile, self.mission)

    def test_local_normal_matches_original_estimator(self):
        support = np.ones(self.dem.shape, bool)
        full = Terrain(self.dem, self.affine, support, box(-20, -20, 20, 20))
        local = LocalTerrain(self.dem, self.affine, support, full.area)
        for point in [[0, 0], [1.173, -3.14], [19, 0]]:
            a, da = full.normal(point, 2, 6)
            b, db = local.normal(point, 2, 6)
            np.testing.assert_allclose(a, b, atol=1e-12)
            self.assertEqual(da["sample_count"], db["sample_count"])

    def test_concave_strips_do_not_bridge_unowned_space(self):
        polygon = Polygon([(0, 0), (10, 0), (10, 10), (7, 10), (7, 3), (3, 3), (3, 10), (0, 10)])
        lines = lines_in_polygon(polygon, 0, 2, 0)
        self.assertTrue(all(polygon.buffer(1e-8).covers(LineString(line)) for line in lines))
        self.assertGreater(len(lines), 5)

    def test_connections_count_once_in_union(self):
        curve = CurvePart(np.array([0., 0.]), np.array([10., 0.]))
        pieces = [Piece("survey", 1, 1, curve), Piece("transfer", 1, 1, curve)]
        complete, survey = nominal_union(pieces, box(0, -2, 10, 2), 2, .2)
        self.assertAlmostEqual(complete.area, survey.area)
        self.assertAlmostEqual(complete.area, 20)

    def test_closed_gate_and_every_connector_validated(self):
        area = box(-30, -30, 30, 30)
        factory = ConnectorFactory(area, 2, CONFIG["connections"])
        gate, tangent = np.array([-15., -15.]), np.array([0., 1.])
        blocks = [(1, 1, [np.array([[-10., 0.], [10., 0.]]), np.array([[10., 6.], [-10., 6.]])])]
        pieces, _ = make_route(blocks, gate, tangent, factory)
        result = check_route(pieces, area, {1: area}, gate, tangent, 2, .15)
        self.assertLess(result["gate_position_error_m"], 1e-7)
        self.assertGreaterEqual(result["minimum_horizontal_radius_m"], 2)

    def test_no_outside_connector_is_silently_accepted(self):
        factory = ConnectorFactory(box(-3, -3, 3, 3), 2, CONFIG["connections"])
        with self.assertRaises(ValueError):
            factory.connect(np.array([0., 2.9]), np.array([.2, 2.9]), np.array([0., 1.]), np.array([0., -1.]))

    def test_boundary_lines_reach_edges_without_bridging_concavity(self):
        area = Polygon([(0, 0), (20, 0), (20, 20), (14, 20), (14, 6), (6, 6), (6, 20), (0, 20)])
        for line in lines_in_polygon(area, 0, 3, 0):
            self.assertTrue(area.buffer(1e-8).covers(LineString(line)))
            self.assertLess(area.boundary.distance(LineString(line).boundary.geoms[0]), 1e-7)
            self.assertLess(area.boundary.distance(LineString(line).boundary.geoms[1]), 1e-7)

    def test_exterior_turns_need_explicit_domain_and_still_respect_it(self):
        area, transit = box(-10, -10, 10, 10), box(-20, -20, 20, 20)
        gate, tangent = np.array([0., -5.]), np.array([0., 1.])
        lines = [np.array([[-10., 0.], [10., 0.]]), np.array([[10., 6.], [-10., 6.]])]
        factory = ConnectorFactory(transit, 2, CONFIG["connections"])
        pieces, _ = make_route([(1, 1, lines)], gate, tangent, factory)
        result = check_route(pieces, area, {1: area}, gate, tangent, 2, .15, transit_area=transit)
        self.assertGreater(result["outside_AOI_length_m"], 0)
        self.assertAlmostEqual(result["outside_permitted_transit_length_m"], 0)
        self.assertAlmostEqual(result["survey_length_outside_owner_m"], 0)
        with self.assertRaises(ValueError):
            check_route(pieces, area, {1: area}, gate, tangent, 2, .15)
        with self.assertRaises(ValueError):
            check_route(pieces, area, {1: box(-9, -9, 9, 9)}, gate, tangent, 2, .15, transit_area=transit)

    def test_exterior_swath_union_counts_only_target_area(self):
        area = box(0, 0, 10, 10)
        piece = Piece("transfer", 0, 0, CurvePart(np.array([0., -1.]), np.array([10., -1.])))
        complete, survey = nominal_union([piece, piece], area, 4, .2)
        self.assertAlmostEqual(complete.area, 10)
        self.assertEqual(survey.area, 0)
        self.assertTrue(area.covers(complete))

    def test_exterior_configuration_is_rejected_by_legacy_3d_loader(self):
        with self.assertRaisesRegex(ValueError, "planar-only"):
            load_inputs(DOCS/"missions/case1_t1_boundary_study.json")

    def test_case1_metric_buffer_does_not_change_coverage_target(self):
        from rasterio.warp import transform_geom
        from shapely.geometry import shape
        mission_path = DOCS/"missions/case1_t1_rov_lass_exterior.json"
        mission = json.loads(mission_path.read_text())
        feature = json.loads((mission_path.parent/mission["target"]["aoi_geometry_path"]).read_text())["features"][0]
        area = shape(transform_geom("EPSG:4326", mission["map"]["metric_planning_crs"], feature["geometry"]))
        transit = transit_domain(mission, mission_path, area, allow_exterior=True)
        self.assertAlmostEqual(area.area, 8637.5, places=4)
        self.assertTrue(transit.covers(area))
        self.assertLess(transit.hausdorff_distance(area.buffer(10, quad_segs=32)), 1e-5)
        self.assertEqual(mission["map"], self.mission["map"])
        self.assertEqual(mission["target"], self.mission["target"])

    def test_causal_step_uses_3d_speed_and_rate_bound(self):
        flat = LocalTerrain(np.full_like(self.dem, -10), self.affine, np.ones(self.dem.shape, bool), box(-20, -20, 20, 20))
        dt, (beta, z, view, hit) = advance(flat, np.array([.01, 0.]), 0, 10, -7, np.array([0., 0.]), 0, 3, .2, 2)
        self.assertLessEqual(abs(beta)/dt, 2+1e-8)
        self.assertAlmostEqual(np.hypot(.01, z+7)/dt, .2, places=8)
        self.assertAlmostEqual(flat.first_hit(np.array([.01, 0., z]), view, 3), 3, places=6)

    def test_complete_causal_flat_route_returns_to_same_pose(self):
        area = box(-15, -15, 15, 15)
        factory = ConnectorFactory(area, 2, CONFIG["connections"])
        gate, tangent = np.array([-10., -10.]), np.array([0., 1.])
        blocks = [(1, 1, [np.array([[-5., 0.], [5., 0.]])])]
        pieces, _ = make_route(blocks, gate, tangent, factory)
        mission = copy.deepcopy(self.mission)
        pose = dict(easting_m=-10, northing_m=-10, elevation_m=-7, heading_deg=0, pitch_deg=0, roll_deg=0)
        mission["route"].update(entry_pose=pose, exit_pose=pose, entry_payload_tilt_deg=0)
        geometry = json.loads((DOCS/"profiles/rov_lass_study_geometry.json").read_text())
        flat = LocalTerrain(np.full_like(self.dem, -10), self.affine, np.ones(self.dem.shape, bool), box(-20, -20, 20, 20))
        samples, metrics, bad = run_reference(pieces, flat, mission, self.profile, geometry, .05, CONFIG["causal_reference"])
        self.assertEqual(bad, [])
        self.assertLess(abs(metrics["finish_reference_height_error_m"]), 1e-7)
        self.assertLess(abs(metrics["finish_lass_tilt_error_deg"]), 1e-7)
        self.assertLessEqual(metrics["time_integration_max_step_s"], .050001)
        self.assertAlmostEqual(metrics["complete_3d_reference_length_m"]/(metrics["complete_duration_h"]*3600), .2, places=7)
        np.testing.assert_allclose(samples[0][2:5], samples[-1][2:5], atol=1e-7)

    def test_gate_cost_and_actual_turn_cost_change_the_order(self):
        costs = np.full((6, 6), 100.)
        costs[0, 4], costs[4, 2] = 1, 1
        start, finish = np.full(6, 100.), np.full(6, 100.)
        start[0], finish[2] = 1, 1
        order, audit = optimize_closed(costs, np.zeros(6), start, finish)
        self.assertEqual(order, [0, 4, 2])
        self.assertEqual(audit["refined_cost_m"], 4)
        self.assertEqual(tour_cost(order, costs, np.zeros(6), start, finish), 4)

    def test_unreachable_gate_does_not_become_an_open_route(self):
        with self.assertRaises(ValueError):
            optimize_closed(np.ones((2, 2)), np.zeros(2), np.zeros(2), np.full(2, np.inf))

    def test_merge_guards_do_not_drift_across_a_chain(self):
        rows = {i: dict(cls=2, psi_deg=angle, mean_slope_deg=8) for i, angle in enumerate([0, 15, 30])}
        settings = CONFIG["turn_aware_refinement"]
        self.assertTrue(compatible([0, 1], rows, settings))
        self.assertFalse(compatible([0, 1, 2], rows, settings))
        rows[1]["cls"] = 3
        self.assertFalse(compatible([0, 1], rows, settings))
        self.assertAlmostEqual(axial_difference(179, 1), 2)

    def test_visibility_bound_prevents_hidden_three_metre_endpoint(self):
        z = -10+5*np.exp(-((self.x-1)/.4)**2)
        terrain = LocalTerrain(z, self.affine, np.ones(z.shape, bool), box(-20, -20, 20, 20))
        xy = np.array([0., 0.])
        height, view, _ = reference_at(terrain, xy, 0, 60, 3)
        self.assertLess(first_range(terrain, xy, height, view, 3, 1e-5), 2)
        bound = VisibilityBounds(terrain, 3, .25, .04, 2, .1, 89)
        _, upper = bound.at(xy, 0, [-20, 90])
        for beta in np.linspace(0, upper, 10):
            height, view, _ = reference_at(terrain, xy, 0, beta, 3)
            self.assertAlmostEqual(first_range(terrain, xy, height, view, 3, 1e-5), 3, places=7)

    def test_reachability_anticipates_narrow_interval_and_finish(self):
        s = np.arange(6.)
        lower, upper = reachable_envelope(s, np.zeros(6), [30, 30, 0, 30, 30, 30], 2, 0, 0)
        np.testing.assert_allclose(upper, [0, 2, 0, 2, 2, 0])
        self.assertTrue(np.all(lower <= upper))

    def test_interleaving_reduces_real_radius_limited_turn_cost(self):
        lines = [np.array([[-10., y], [10., y]])[::(-1 if i % 2 else 1)] for i, y in enumerate(range(0, 24, 4))]
        factory = ConnectorFactory(box(-40, -40, 40, 50), 2, CONFIG["connections"])
        def length(values):
            return sum(connection_cost(factory, a[-1], b[0], (a[-1]-a[0])/20, (b[-1]-b[0])/20)
                       for a, b in zip(values[:-1], values[1:]))
        new = sequence_lines(lines, factory, CONFIG["turn_aware_refinement"])
        self.assertLess(length(new), length(lines))
        self.assertEqual(sorted(tuple(sorted(map(tuple, a))) for a in new),
                         sorted(tuple(sorted(map(tuple, a))) for a in lines))

    def test_point_height_bound_is_separate_from_viewing_range(self):
        z = -10-1.5*self.x
        terrain = LocalTerrain(z, self.affine, np.ones(z.shape, bool), box(-20, -20, 20, 20))
        xy = np.array([0., 0.])
        height, view, _ = reference_at(terrain, xy, 0, 30, 3)
        self.assertAlmostEqual(first_range(terrain, xy, height, view, 3, 1e-5), 3, places=7)
        self.assertLess(height-terrain.height(xy), 1)
        bound = VisibilityBounds(terrain, 3, .25, .04, 2, .1, 89, minimum_vertical=1)
        _, upper = bound.at(xy, 0, [-20, 90])
        height, view, _ = reference_at(terrain, xy, 0, upper, 3)
        self.assertGreaterEqual(height-terrain.height(xy), 1)

    def test_impossible_endpoint_visibility_is_not_silently_reset(self):
        with self.assertRaises(ValueError):
            reachable_envelope(np.arange(3.), [-10]*3, [10]*3, 2, 20, 0)


if __name__ == "__main__":
    unittest.main()
