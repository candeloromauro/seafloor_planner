import unittest

import numpy as np
from prepare_pivots import Schedule, rest_clock
from run import pose_at


class PivotTests(unittest.TestCase):
    def test_rest_to_rest_triangular_and_saturated(self):
        # Native ROV limits: 10 deg/s, 5 deg/s2. A 90-degree turn needs
        # 2 s to accelerate, 7 s of cruise and 2 s to stop.
        for distance,total in [(90.,11.),(5.,2.)]:
            t=rest_clock(np.array([0.,distance/2,distance]),10.,5.)
            np.testing.assert_allclose(t,[0,total/2,total])

    def test_pivot_wraps_short_way_and_never_translates_or_acquires(self):
        plan=Schedule([10.,20.],np.deg2rad(179),0.)
        plan.pivot(np.deg2rad(-179),np.deg2rad(10),np.deg2rad(5))
        self.assertAlmostEqual(plan.events[0]["turn_deg"],2.)
        np.testing.assert_allclose(np.concatenate(plan.xy),np.tile([10.,20.],(len(np.concatenate(plan.xy)),1)))
        self.assertTrue(np.all(np.concatenate(plan.leg)==-1))
        self.assertEqual(np.concatenate(plan.ideal).sum(),0.)
        self.assertGreater(np.concatenate(plan.dt).sum(),0.)

    def test_pose_does_not_smear_instant_turn_into_adjacent_survey_line(self):
        class Flat:
            def sample(self,x,y):
                return [np.zeros_like(x)]
        t=np.array([0.,1.,1.,1.,2.])
        schedule=dict(t=t,xy=np.array([[0.,0],[1,0],[1,0],[1,0],[1,1]]),
                      pitch=np.zeros(5),supported=np.ones(4,bool))
        stations={"heading_rad":np.deg2rad([0,0,45,90,90])}
        mount=dict(translation_m=dict(value=[0,0,0]),rotation_wxyz=dict(value=[1,0,0,0]))
        pose,i=pose_at(np.array([.999,1.,1.001]),schedule,stations,Flat(),3.,mount)
        np.testing.assert_array_equal(i,[0,3,3])
        np.testing.assert_allclose(pose[:,3:6],[[1,0,0],[0,1,0],[0,1,0]],atol=1e-10)
        np.testing.assert_allclose(pose[:,:3],[[.999,0,3],[1,0,3],[1,.001,3]],atol=1e-10)
