"""Primitive geometry and view-pair gates independent of any archived scores."""
import unittest
import numpy as np

from t3_local_paths import Boulder, geometry
from t3_view_score import face_labels, pair_angle


class BoulderTests(unittest.TestCase):
    def setUp(self):
        self.b=Boulder([.6,-.4],dict(center=[0,0],radii=[6,3],angle=.4),
                       dict(outline_padding_m=1,gate_outside_outline_m=2))

    def test_intersection_uses_the_actual_summit_and_ellipse(self):
        t=np.linspace(-np.pi,np.pi,50)
        v=(self.b.rim(t)-self.b.center)@self.b.R/self.b.radii
        np.testing.assert_allclose((v*v).sum(axis=1),1)
        d=self.b.rim(t)-self.b.summit
        np.testing.assert_allclose(d/np.linalg.norm(d,axis=1)[:,None],np.column_stack([np.cos(t),np.sin(t)]),atol=1e-12)

    def test_spokes_alternate_motion_but_always_face_inward(self):
        legs=geometry("radial",14,self.b,{})
        np.testing.assert_allclose(legs[0][1].xy[0],self.b.gate)
        np.testing.assert_allclose(legs[-1][1].xy[-1],self.b.gate)
        for (_,a,_),(_,b,_) in zip(legs,legs[1:]):
            np.testing.assert_allclose(a.xy[-1],b.xy[0],atol=1e-9)
        survey=[(c,face) for k,c,face in legs if k=="survey"]
        self.assertEqual(len(survey),14)
        for i,(c,h) in enumerate(survey):
            view=self.b.summit-c.xy.mean(axis=0)
            yaw=np.array([np.cos(h),np.sin(h)])
            np.testing.assert_allclose(view/np.linalg.norm(view),yaw,atol=1e-12)
            self.assertEqual((c.xy[-1]-c.xy[0])@yaw>0,i%2==0)

    def test_cap_and_geographic_flanks(self):
        p=np.array([[1,1,5],[0,1,0],[1,0,0],[0,-1,0],[-1,0,0]])
        np.testing.assert_equal(face_labels(p,[0,0],5),[0,1,2,3,4])

    def test_duplicate_or_excessive_separation_is_not_a_valid_pair(self):
        t=np.radians([0,0,30,110]);centers=np.column_stack([np.cos(t),np.sin(t),np.zeros(4)])
        self.assertAlmostEqual(pair_angle(np.zeros(3),centers,60),30)
        self.assertAlmostEqual(pair_angle(np.zeros(3),centers[:2],60),0)
        self.assertAlmostEqual(pair_angle(np.zeros(3),centers[[0,3]],60),0)
