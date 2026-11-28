"""Analytical and support-handling tests for the acoustic geometry screen."""

import unittest
import numpy as np
from rasterio.transform import from_origin
from shapely.geometry import box

from resolve_case1_initial_pose import Terrain
from multibeam_geometry import RayTerrain, HIT, UNKNOWN, NO_HIT, fan_basis, footprint_axes, surface_projection
from case1_multibeam_screen import update_cells


class AcousticGeometryTests(unittest.TestCase):
    def terrain(self, slope_x=0, slope_y=0, cross=0):
        a = from_origin(-20.25, 20.25, .5, .5)
        rr, cc = np.indices((81, 81))
        x, y = -20+cc*.5, 20-rr*.5
        z = -10+slope_x*x+slope_y*y+cross*x*y
        return Terrain(z, a, np.ones(z.shape, bool), box(-20, -20, 20, 20))

    def test_flat_first_hits_and_footprint_axes_match_analytic_geometry(self):
        angles = np.radians([-60, -43, 0, 43, 60])
        _, _, _, along, d, across = fan_basis(np.array([0.]), np.array([0.]), angles)
        d, across = d[0], across[0]
        p = np.tile([0., 0., -7.], (len(angles), 1))
        r, q, normal, state = RayTerrain(self.terrain()).trace(p, d, 10)
        np.testing.assert_equal(state, HIT)
        np.testing.assert_allclose(r, 3/np.cos(angles), atol=1e-8)
        np.testing.assert_allclose(q[:, 2], -10, atol=1e-8)
        widths = np.radians([1., .5])
        major, minor = footprint_axes(r, d, normal, np.repeat(along, len(angles), axis=0), across, widths)
        lengths = np.array([3*widths[0]/np.cos(angles), 3*widths[1]/np.cos(angles)**2])
        np.testing.assert_allclose(major, lengths.max(axis=0), atol=1e-10)
        np.testing.assert_allclose(minor, lengths.min(axis=0), atol=1e-10)

    def test_vector_bilinear_hits_match_existing_scalar_resolver(self):
        terrain = self.terrain(.2, -.1, .01)
        rng = np.random.default_rng(42)
        p = np.column_stack((rng.uniform(-4, 4, 60), rng.uniform(-4, 4, 60), np.full(60, -6.)))
        d = np.column_stack((rng.uniform(-.3, .3, 60), rng.uniform(-.3, .3, 60), np.full(60, -1.)))
        d /= np.linalg.norm(d, axis=1)[:, None]
        ranges, _, _, state = RayTerrain(terrain).trace(p, d, 8)
        np.testing.assert_equal(state, HIT)
        expected = [terrain.first_hit(a, b, 8) for a, b in zip(p, d)]
        np.testing.assert_allclose(ranges, expected, atol=1e-7)

    def test_missing_support_before_hit_is_unknown_not_a_farther_hit(self):
        terrain = self.terrain()
        terrain.valid[:, 42:44] = False
        d = np.array([[1., 0., -1.]])/np.sqrt(2)
        ranges, _, _, status = RayTerrain(terrain).trace(np.array([[0., 0., -7.]]), d, 8)
        self.assertEqual(status[0], UNKNOWN)
        self.assertTrue(np.isnan(ranges[0]))

    def test_missing_terrain_beyond_first_hit_does_not_invalidate_it(self):
        terrain = self.terrain()
        terrain.valid[:, 50:] = False
        d = np.array([[1., 0., -1.]])/np.sqrt(2)
        r, _, _, state = RayTerrain(terrain).trace(np.array([[0., 0., -7.]]), d, 10)
        self.assertEqual(state[0], HIT)
        self.assertAlmostEqual(r[0], 3*np.sqrt(2), places=7)

    def test_upward_ray_has_no_bottom_hit(self):
        _, _, _, status = RayTerrain(self.terrain()).trace(np.array([[0., 0., -7.]]), np.array([[0., 0., 1.]]), 8)
        self.assertEqual(status[0], NO_HIT)

    def test_projected_sampling_uses_surface_velocity_not_only_vehicle_speed(self):
        normal = np.array([[-1., 0., 1.]])/np.sqrt(2)
        ray = np.array([[0., 0., -1.]])
        projected = surface_projection(np.array([[.2, 0., 0.]]), ray, normal)
        np.testing.assert_allclose(projected, [[.2, 0., .2]])
        self.assertGreater(np.linalg.norm(projected)/5, .05)

    def test_joint_cell_observation_not_independent_minima(self):
        best = np.full((3, 6), np.inf)
        values = np.array([[1.2, .12, .02, .03, .01, 10], [.9, .09, .04, .04, .02, 20]])
        update_cells(best, np.array([1, 1]), values)
        np.testing.assert_equal(best[1], values[1])
        update_cells(best, np.array([], dtype=int), np.empty((0, 6)))
        self.assertTrue(np.isinf(best[0]).all())


if __name__ == "__main__":
    unittest.main()
