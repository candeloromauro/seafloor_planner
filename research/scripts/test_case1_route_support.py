"""Small cases with known answers for the horizontal map-support preflight."""

import unittest

from affine import Affine
import numpy as np
from shapely.geometry import Point, box
from case1_route_support import corridor_request, evaluate, horizontal_radius, moving_line, support_polygon


class SupportTests(unittest.TestCase):
    def test_support_starts_at_dem_centers_and_preserves_holes(self):
        mask = np.ones((3, 3), dtype=bool)
        mask[1, 1] = False
        surface = support_polygon(mask, Affine(1,0,0,0,-1,3), box(-5,-5,5,5))
        self.assertEqual(surface.bounds, (.5,-.5,3.5,2.5))
        self.assertAlmostEqual(surface.area, 8.)
        self.assertFalse(surface.covers(Point(2,1)))

    def test_repeated_traversals_and_stationary_yaw(self):
        def part(kind, a, b):
            return dict(kind=kind,curve=dict(type="straight",start=a,end=b,length_m=10,
                                            max_abs_curvature_inv_m=0))
        a, b = [0,5], [10,5]
        rotation = dict(kind="turn",curve=dict(type="stationary_yaw",start=b,end=b,
                                              max_abs_curvature_inv_m=None))
        route = dict(complete_planar_length_m=20, pieces=[part("survey",a,b),rotation,part("return",b,a)])
        record = evaluate(route,box(0,0,10,10),1,.25)
        self.assertEqual(record["center_supported_m"],20)
        self.assertAlmostEqual(record["envelope_supported_m"],16,delta=.004)
        self.assertEqual(record["stationary_yaws_without_full_support"],1)

    def test_margin_is_used_once_and_attitude_matters(self):
        limits=[dict(axis=k,tracking_tolerance={"value":0}) for k in ("surge","sway","heave","roll","pitch")]
        vehicle={"body_frame":{"id":"body"},"minimum_hull_clearance_m":{"value":1},"axes":limits}
        hull=dict(includes_payload_sweep=True, reference_frame="body",size_xyz_m={"value":[4,6,2]},
                  center_m={"value":[0,0,-1]})
        self.assertAlmostEqual(horizontal_radius(vehicle,hull),5)
        limits[-1]["tracking_tolerance"]["value"]=2
        self.assertGreater(horizontal_radius(vehicle,hull),5)

    def test_corridor_requests_only_missing_terrain_and_does_not_double_count_yaw(self):
        yaw = dict(kind="turn",curve=dict(type="stationary_yaw",start=[0,0],end=[0,0],
                                         max_abs_curvature_inv_m=None))
        supported = box(-5,-5,0,5)
        missing = corridor_request(dict(pieces=[yaw,yaw]),supported,1,.25)
        self.assertAlmostEqual(missing.area,np.pi/2,delta=.003)
        self.assertEqual(missing.intersection(supported).area,0)

    def test_mirrored_curve_hits_analytic_ends(self):
        # Construct a valid mirrored pair from its midpoint/tangent conditions.
        u, scale = .4,3.
        turn = 2*(u*u + np.arctan(2*u*u))
        chord = 2*scale*u*np.cos(u*u-turn/2)
        end = chord*np.array([np.cos(turn/2),np.sin(turn/2)])
        curve = dict(type="mirrored_fermat",start=[0,0],end=end,u_max=u,scale_m=scale,
                     turn_rad=turn,heading_rad=0)
        line = moving_line(curve,.05)
        xy = np.array(line.coords)
        np.testing.assert_allclose(xy[0],[0,0])
        np.testing.assert_allclose(xy[-1],end)
        self.assertLessEqual(np.linalg.norm(np.diff(xy,axis=0),axis=1).max(),.05+1e-12)


if __name__=="__main__":
    unittest.main()
