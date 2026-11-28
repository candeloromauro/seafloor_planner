"""Synthetic checks for the small study-pose calculator, not mission validation."""

import copy
import json
from pathlib import Path
import unittest

import numpy as np
from rasterio.transform import from_origin
from shapely.geometry import box

from resolve_case1_initial_pose import Terrain, rotation, solve_pose


class InitialPoseTests(unittest.TestCase):
    def setUp(self):
        self.geometry = json.loads((Path(__file__).resolve().parents[1]
                                    / "profiles/rov_lass_study_geometry.json").read_text())
        self.pose = dict(easting_m=0.0, northing_m=0.0, heading_deg=0.0,
                         pitch_deg=0.0, roll_deg=0.0)
        self.affine = from_origin(-10.25, 10.25, 0.5, 0.5)
        rr, cc = np.indices((41, 41))
        self.x, self.y = -10 + cc*.5, 10 - rr*.5

    def terrain(self, z):
        return Terrain(z, self.affine, np.ones(z.shape, bool), box(-10, -10, 10, 10))

    def solve(self, z, geometry=None, limits=(-20, 90)):
        return solve_pose(self.terrain(z), self.pose, geometry or self.geometry, 3, limits, 2)

    def test_flat(self):
        result = self.solve(np.full_like(self.x, -10))
        self.assertAlmostEqual(result["body_reference_world_enu_m"][2], -7)
        self.assertAlmostEqual(result["initial_lass_tilt_deg"], 0)
        self.assertAlmostEqual(result["first_intersection_range_m"], 3)

    def test_north_slope(self):
        result = self.solve(-10 + .2*self.y)
        self.assertAlmostEqual(result["initial_lass_tilt_deg"], np.degrees(np.arctan(.2)), places=5)
        self.assertAlmostEqual(result["body_reference_world_enu_m"][2], -10+3*np.sqrt(1+.2**2), places=6)

    def test_cross_slope_and_heading(self):
        z = -10 + .3*self.x
        north = self.solve(z)
        self.assertAlmostEqual(north["initial_lass_tilt_deg"], 0)
        self.assertAlmostEqual(north["residual_plane_incidence_deg"], np.degrees(np.arctan(.3)), places=5)
        self.pose["heading_deg"] = 90
        east = self.solve(z)
        self.assertAlmostEqual(east["initial_lass_tilt_deg"], np.degrees(np.arctan(.3)), places=5)

    def test_nonzero_lever_arms(self):
        geometry = copy.deepcopy(self.geometry)
        geometry["mounting"]["body_to_pivot_translation_body_m"] = [.5, .2, 1]
        geometry["mounting"]["pivot_to_sonar_translation_tilted_pivot_m"] = [.2, 0, .1]
        result = self.solve(np.full_like(self.x, -10), geometry)
        np.testing.assert_allclose(result["sonar_world_enu_m"], [.2, .7, -7], atol=1e-8)
        self.assertAlmostEqual(result["body_reference_world_enu_m"][2], -5.9)

    def test_lever_arm_rotates_with_tilt(self):
        geometry = copy.deepcopy(self.geometry)
        geometry["mounting"]["pivot_to_sonar_translation_tilted_pivot_m"] = [1, 0, 0]
        result = self.solve(-10 + .2*self.y, geometry)
        beta = np.arctan(.2)
        offset = np.array(result["sonar_world_enu_m"]) - result["body_reference_world_enu_m"]
        np.testing.assert_allclose(offset, [0, np.cos(beta), np.sin(beta)], atol=1e-7)

    def test_saturation_retains_residual(self):
        result = self.solve(-10 - self.y, limits=(-20, 90))
        self.assertAlmostEqual(result["initial_lass_tilt_deg"], -20, places=5)
        self.assertGreater(result["residual_plane_incidence_deg"], 24.9)

    def test_first_of_two_quadratic_intersections(self):
        terrain = self.terrain(-self.x*self.y)
        distance = terrain.first_hit(np.array([-2., -2., -1.]),
                                     np.array([1., 1., 0.])/np.sqrt(2), 6)
        self.assertAlmostEqual(distance, np.sqrt(2), places=6)

    def test_unsupported_terrain_rejected(self):
        z = np.full_like(self.x, -10)
        z[20, 20] = np.nan
        with self.assertRaisesRegex(ValueError, "unsupported"):
            self.solve(z)

    def test_invalid_orientation_rejected(self):
        with self.assertRaises(ValueError):
            rotation(np.diag([1, 1, -1]))

    def test_unsupported_config_not_ignored(self):
        geometry = copy.deepcopy(self.geometry)
        geometry["terrain_surface"]["interpolation"] = "nearest"
        with self.assertRaisesRegex(ValueError, "Unsupported"):
            self.solve(np.full_like(self.x, -10), geometry)

    def test_nonconvergence_is_an_error(self):
        geometry = copy.deepcopy(self.geometry)
        geometry["initial_pose_solver"]["max_iterations"] = 1
        with self.assertRaisesRegex(ValueError, "did not converge"):
            self.solve(-10 + .2*self.y, geometry)


if __name__ == "__main__":
    unittest.main()
