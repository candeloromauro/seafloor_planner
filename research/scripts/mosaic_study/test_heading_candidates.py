import unittest

import numpy as np

from heading_candidates import fit_axes


class TerrainAxesTests(unittest.TestCase):
    def test_east_dipping_plane_on_north_elongated_aoi(self):
        e, n = (x.ravel() for x in np.meshgrid(np.arange(4.), np.arange(8.)))
        z = -0.1 * e - 100
        z[0] = np.nan  # Missing elevations must not change the requested AOI shape.
        axes = fit_axes(e + 562000, n + 4030000, z)
        self.assertEqual(axes["aoi_cells"], 32)
        self.assertEqual(axes["cells_with_elevation"], 31)
        self.assertAlmostEqual(axes["aoi_long_axis_deg"], 0)
        self.assertAlmostEqual(axes["downslope_deg"], 90)
        self.assertAlmostEqual(axes["dip_deg"], np.degrees(np.arctan(0.1)))
        self.assertAlmostEqual(axes["plane_r2"], 1)

    def test_flat_square_has_no_preferred_axis(self):
        e, n = (x.ravel() for x in np.meshgrid(np.arange(3.), np.arange(3.)))
        axes = fit_axes(e, n, np.ones_like(n))
        self.assertIsNone(axes["aoi_long_axis_deg"])
        self.assertIsNone(axes["fall_line_deg"])
        self.assertIsNone(axes["contour_deg"])
        self.assertIsNone(axes["plane_r2"])

    def test_one_profile_does_not_determine_a_plane(self):
        e = np.arange(5.)
        axes = fit_axes(e, np.zeros_like(e), e)
        self.assertIsNone(axes["dip_deg"])
        self.assertAlmostEqual(axes["aoi_long_axis_deg"], 90)
