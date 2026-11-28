"""Regression tests for evidence selection, clipped passes and complete costs."""
import sys
from pathlib import Path
import unittest

import numpy as np
from affine import Affine
from shapely.geometry import Polygon, LineString

from case1_targeted_routes import persistent_failures, failure_patches, clipped_candidate, insert_repairs
from case1_route_geometry import Piece

sys.path.insert(0, "/Users/mcandeloro/python_projects/offline_cpp")
from src.route_curves import CurvePart


class StraightFactory:
    def connect(self, p, q, t0, t1):
        return [CurvePart(p, q)]


class TargetedTests(unittest.TestCase):
    def test_failures_require_finite_joint_failure_at_each_resolution(self):
        a = {"target": np.array([[True, True, True, False]]),
             "best": np.array([[[1.1], [np.inf], [1.2], [2.]]])}
        b = {"target": a["target"], "best": np.array([[[1.3], [1.2], [.9], [2.]]])}
        np.testing.assert_array_equal(persistent_failures([a, b]), [[True, False, False, False]])

    def test_mask_changes_rejected(self):
        a = {"target": np.array([[True]]), "best": np.array([[[2.]]])}
        b = {**a, "target": np.array([[False]])}
        with self.assertRaises(ValueError):
            persistent_failures([a, b])

    def test_patch_audit_preserves_all_failures(self):
        failed = np.zeros((20, 20), bool)
        failed[2:5, 2:5] = True
        failed[17, 17] = True
        patches = failure_patches(failed, Affine(.5, 0, 0, 0, -.5, 10), {"cluster_link_radius_m": 1})
        self.assertEqual(sum(p["count"] for p in patches), failed.sum())
        self.assertEqual(len(patches), 2)

    def test_clipped_pass_does_not_bridge_concavity(self):
        area = Polygon([(0, 0), (10, 0), (10, 10), (7, 10), (7, 3), (3, 3), (3, 10), (0, 10)])
        line = clipped_candidate(np.array([[1., 7.], [2., 7.]]), 0, area,
            {"candidate_endpoint_padding_m": 20., "minimum_candidate_line_length_m": 12.})
        self.assertTrue(area.covers(LineString(line)))
        self.assertLessEqual(line[:, 0].max(), 3)

    def test_insertion_cost_includes_replaced_connections_and_preserves_strips(self):
        start, end = np.array([0., 0.]), np.array([10., 0.])
        original = Piece("survey", 0, 0, CurvePart(start, end))
        pieces = [original, Piece("return", 0, 0, CurvePart(end, start))]
        candidate = {"line": np.array([[11., 0.], [14., 0.]]), "gain": np.ones((2, 2), bool),
                     "patch": 1, "heading": 0., "reverse": False}
        result, audit = insert_repairs(pieces, [candidate], start, np.array([1., 0.]), StraightFactory(),
            {"insertion_gap_candidates": 2, "maximum_extra_complete_planar_length_fraction": 1.,
             "minimum_predicted_new_target_cells": 1})
        self.assertEqual(len(audit), 1)
        self.assertTrue(any(p is original for p in result))
        self.assertAlmostEqual(sum(p.curve.length for p in result)-20., audit[0]["added_complete_length_m"])
        np.testing.assert_array_equal(result[-1].curve.end, start)

    def test_no_candidates_leaves_route_unchanged(self):
        a, b = np.array([0., 0.]), np.array([10., 0.])
        pieces = [Piece("survey", 0, 0, CurvePart(a, b)), Piece("return", 0, 0, CurvePart(b, a))]
        result, audit = insert_repairs(pieces, [], a, np.array([1., 0.]), StraightFactory(),
            {"maximum_extra_complete_planar_length_fraction": .25})
        self.assertEqual(audit, [])
        self.assertTrue(all(a is b for a, b in zip(pieces, result)))


if __name__ == "__main__":
    unittest.main()
