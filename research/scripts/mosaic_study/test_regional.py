import unittest

import numpy as np
from scipy import sparse
from run import build_mosaic
from regional_case1 import Ellipse, inward_yaw


class RegionalTests(unittest.TestCase):
    def test_local_mosaic_can_be_separate_from_global(self):
        # Two distinct passes each see a separate area twice. The last cell is
        # a perfectly connected local product, not part of the larger mosaic.
        F=sparse.csr_matrix([[1.,1.,0.],[1.,1.,0.],[0.,0.,1.],[0.,0.,1.]])
        ids=np.array([0,3,1,4])
        cfg=dict(minimum_images_per_patch_in_one_component=2,minimum_along_strip_overlap=.8,
                 minimum_across_strip_overlap=.6,spatial_cross_pass=True)
        audit={}
        _,best,graph=build_mosaic(F,ids,np.ones(4,bool),np.ones(3),cfg,audit,np.array([False,False,True]))
        np.testing.assert_array_equal(best,[True,True,False])
        self.assertEqual(graph["components"],2)
        self.assertEqual(graph["cross_links"],2)
        self.assertEqual(audit["best_single_component_feature_fraction"],1.)

    def test_closed_orbit_tangent_radius_and_inward_yaw(self):
        orbit=Ellipse([100.,200.],[8.,5.],.45,2.3)
        u=np.linspace(0,1,301)
        pts=orbit.points(u)
        np.testing.assert_allclose(pts[0],pts[-1])
        self.assertAlmostEqual(1/orbit.max_abs_curvature,25/8)
        h=orbit.heading(u)
        numerical=np.diff(pts,axis=0)
        mid=orbit.heading((u[:-1]+u[1:])/2)
        np.testing.assert_allclose(numerical/np.linalg.norm(numerical,axis=1)[:,None],
                                   np.c_[np.cos(mid),np.sin(mid)],atol=1e-9)
        kinds=np.full(len(pts),"orbit",dtype="U10"); kinds[:8]="survey"; kinds[-8:]="survey"
        kinds[8:20]="transfer"; kinds[-20:-8]="transfer"
        yaw=inward_yaw(orbit.center,4.)(u*orbit.length,pts,h,kinds)
        facing=np.c_[np.cos(yaw),np.sin(yaw)]
        delta=orbit.center-pts
        np.testing.assert_allclose(facing[kinds=="orbit"],(delta/np.linalg.norm(delta,axis=1)[:,None])[kinds=="orbit"])
        np.testing.assert_allclose(facing[kinds=="survey"],np.c_[np.cos(h),np.sin(h)][kinds=="survey"])
