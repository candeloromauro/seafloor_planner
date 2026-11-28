"""Independent analytical checks for the terrain-aware scorer and graph."""
import subprocess
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from affine import Affine
from scipy import sparse

from run import HERE, Rays, build_mosaic


class OpticalGeometryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        project=Path.home()/"cpp_projects/seafloor_planner/acquisition"
        cls.lib=Path(cls.tmp.name)/"test.so"
        subprocess.run(["c++","-std=c++17","-shared","-fPIC","-I"+str(project/"include"),
                        str(HERE/"pinhole.cpp"),str(project/"src/ray_surface.cpp"),"-o",str(cls.lib)],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def observe(self, point, limit=.0031, shift=0., ridge=False, hole=False):
        grid=SimpleNamespace(z=np.zeros((31,31)),rect=np.ones((31,31),np.uint8),
                             affine=Affine(.25,0,-3.875,0,-.25,3.875))
        if ridge: grid.z[:,19]=2.2  # x = 1 m, in front of the requested point.
        if hole: grid.rect[:,18]=0
        native=Rays(self.lib,grid)
        poses=np.tile([0.,0.,3.,1.,0.,0.,0.,-1.,0.,0.,0.,-1.],(3,1))
        poses[1,0]-=shift/2
        poses[2,0]+=shift/2
        params=np.array([1000.,1000.,1000.,1000.,2001.,2001.,2.,5.,limit,1.])
        try:
            return native.observe(poses,params,np.array([[*point,0.,0.,1.]]))[0]
        finally:
            native.lib.free_grid(native.ptr)

    def test_flat_gsd_and_motion_blur(self):
        self.assertEqual(self.observe((0.,0.,0.)),6)
        self.assertEqual(self.observe((0.,0.,0.),limit=.0029),4)
        self.assertEqual(self.observe((0.,0.,0.),shift=.0033),5)

    def test_visibility_and_missing_support_are_different(self):
        self.assertEqual(self.observe((2.,0.,0.)),6)
        self.assertEqual(self.observe((2.,0.,0.),ridge=True),2)
        self.assertEqual(self.observe((2.,0.,0.),hole=True),1)


class MosaicTests(unittest.TestCase):
    def test_two_core_denominators_do_not_change_the_mosaic(self):
        F=sparse.csr_matrix([[1.,1,0],[1.,1,0],[0,0,1],[0,0,1]])
        cfg=dict(minimum_images_per_patch_in_one_component=2,minimum_along_strip_overlap=.8,
                 minimum_across_strip_overlap=.6,spatial_cross_pass=True)
        masks=dict(original=np.array([False,False,True]),shared=np.array([False,True,True]))
        audit={}
        _,best,_=build_mosaic(F,np.array([0,0,1,1]),np.ones(4,bool),np.ones(3),cfg,audit,masks)
        np.testing.assert_array_equal(best,[True,True,False])
        self.assertEqual(audit,dict(original=1.,shared=.5))

    def test_overlap_audit_includes_an_unlinked_neighbor(self):
        # The first two frames see the same patch, but are only allowed to
        # connect across track when their assigned strips are physical neighbors.
        F=sparse.csr_matrix([[1.,0],[1.,0],[0.,1]])
        cfg=dict(minimum_images_per_patch_in_one_component=2,minimum_along_strip_overlap=.8,
                 minimum_across_strip_overlap=.6)
        audit={}
        _,best,graph=build_mosaic(F,np.array([0,2,1]),np.ones(3,bool),np.ones(2),cfg,audit)
        self.assertEqual(graph["cross_links"],0)  # Physical neighbors, not temporal neighbors.
        self.assertFalse(best.any())
        self.assertEqual([p["accepted_pairs"] for p in audit["adjacent_pairs"]],[0,0])
        _,best,graph=build_mosaic(F,np.array([0,1,2]),np.ones(3,bool),np.ones(2),cfg,audit)
        self.assertEqual(graph["cross_links"],1)
        self.assertEqual([p["max_overlap"] for p in audit["adjacent_pairs"]],[1.,0.])
        np.testing.assert_array_equal(best,[True,False])

    def test_area_weight_and_physical_neighbors(self):
        # Images visit strip 2 before strip 1. One shared unit patch is
        # 1/5 (not 1/2) of the wider usable surface footprint.
        F=sparse.csr_matrix([[1.,1,0],[1,1,0],[0,1,1],[0,1,1],[0,1,1]])
        cfg=dict(minimum_images_per_patch_in_one_component=2,minimum_along_strip_overlap=.8,
                 minimum_across_strip_overlap=.6)
        _,best,g=build_mosaic(F,np.array([0,0,2,2,1]),np.ones(5,bool),np.array([4.,1,1]),cfg)
        self.assertEqual(g["components"],2)
        np.testing.assert_array_equal(best,[True,True,False])

    def test_masked_trigger_breaks_along_strip_chain(self):
        F=sparse.csr_matrix(np.ones((3,2)))
        cfg=dict(minimum_images_per_patch_in_one_component=2,minimum_along_strip_overlap=.8,
                 minimum_across_strip_overlap=.6)
        counts,best,g=build_mosaic(F,np.zeros(3),np.array([True,False,True]),np.ones(2),cfg)
        self.assertEqual(g["along_links"],0)
        self.assertTrue(np.all(counts==2))
        self.assertFalse(best.any())
