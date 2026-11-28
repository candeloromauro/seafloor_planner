import unittest
from types import SimpleNamespace

import numpy as np
from shapely.geometry import box

from prepare_pivots import motion_groups, rest_clock
from straight_through import joins, search


def stroke(a,b,r=1):return dict(curve=dict(start=a,end=b),region=r)


class StraightThroughTests(unittest.TestCase):
    def setUp(self):
        self.area=box(0,0,10,5)
        self.zone=box(4,0,6,5)
        self.zones={1:dict(bearing=90,polygon=self.area.difference(self.zone)),2:dict(bearing=0,polygon=self.zone)}
        self.strokes=[stroke([0,2],[4,2]),stroke([6,2],[10,2]),stroke([5,5],[5,0],2)]

    def test_crosses_another_owner_but_not_a_hole(self):
        self.assertEqual(joins(self.strokes,self.zones,self.area),{(1,2),(-2,-1)})
        self.assertFalse(joins(self.strokes,self.zones,self.area.difference(box(4.4,1,4.6,3))))

    def test_forbidden_or_uneconomical_crossings_not_forced(self):
        p=dict(yaw_speed_deg_s=10.,yaw_accel_deg_s2=5.,translation_accel_mps2=.05)
        edges={(1,2),(-2,-1)}
        t,old=search(self.strokes,edges,np.array([0,2]),0.,p,edges,.2)
        self.assertEqual(t,[(1,),(2,),(3,)])
        t,new=search(self.strokes,edges,np.array([0,2]),0.,p,set(),.2)
        self.assertLess(new,old)
        self.assertIn((1,2),t)

    def test_one_motion_but_two_survey_intervals(self):
        def p(k,a,b):
            return SimpleNamespace(kind=k,curve=SimpleNamespace(start=np.array(a),end=np.array(b)))
        a=p("survey",[0,0],[4,0]);bridge=p("through",[4,0],[6,0]);b=p("survey",[6,0],[10,0])
        self.assertEqual(list(motion_groups([a,bridge,b])),[(0,[a,bridge,b])])
        t=rest_clock(np.array([0.,4.,6.,10.]),.2,.05)
        self.assertAlmostEqual(t[2]-t[1],10.)  # Cruise through both camera gates.
        for bad in [[bridge,b],[a,bridge],[a,bridge,p("survey",[6,0],[6,4])]]:
            with self.assertRaises(ValueError):list(motion_groups(bad))
