"""Analytical checks for local scoring, heading assignment, and clipped-stroke clocks."""
import itertools
import unittest

import numpy as np
from scipy import sparse

from run import build_mosaic
from whole_map_design import choose_headings, clipped_strokes, sequence_blocks
from shapely.geometry import LineString,box
from regional_case1 import order_blocks
from case1_multibeam_screen import station_distances


class WholeMapTests(unittest.TestCase):
    def test_survey_clip_joins_touching_intervals_not_foreign_bays(self):
        zone=box(0,0,9,5).difference(box(2,1,3,6).union(box(5,3,7,6)))
        strokes=clipped_strokes(LineString([(10,3),(-1,3)]),zone)
        np.testing.assert_allclose(strokes,[[[9,3],[3,3]],[[2,3],[0,3]]])

    def test_block_order_matches_reference_on_asymmetric_fixture(self):
        rng=np.random.default_rng(14)
        blocks=[(i,i,[rng.uniform(0,10,(2,2))]) for i in range(7)]
        gate=np.array([0.,0.])
        self.assertEqual(sequence_blocks(blocks,gate),order_blocks(blocks,gate))

    def test_optimum_includes_fixed_remainder_and_interface_length(self):
        gain=np.array([[0,100],[9,12],[0,18]],float)
        edges=[(0,1,8.),(1,2,2.)]
        def value(a):
            return sum(gain[i,v] for i,v in enumerate(a))-sum(w for i,j,w in edges if a[i]!=a[j])
        possible=[(0,*q) for q in itertools.product(range(2),repeat=2)]
        choice=choose_headings(gain,edges,0,1.)
        self.assertEqual(choice[0],0)
        self.assertEqual(value(choice),max(map(value,possible)))
        np.testing.assert_array_equal(choose_headings(gain,edges,0,0.),[0,1,1])

    def test_local_score_never_pools_unlinked_components(self):
        F=sparse.csr_matrix([[1.,1,0,0],[1.,1,0,0],[0,0,1,1],[0,0,1,1]])
        cfg=dict(minimum_images_per_patch_in_one_component=2,minimum_along_strip_overlap=.8,
                 minimum_across_strip_overlap=.6,spatial_cross_pass=True)
        for usable,expected in [(np.ones(4,bool),[1,2]),(np.zeros(4,bool),[0,0])]:
            audit={}
            build_mosaic(F,np.array([0,0,1,1]),usable,np.ones(4),cfg,audit,region_ids=np.array([0,1,1,1]))
            self.assertEqual(audit["region_max_patches"],expected)

    def test_last_station_exact_and_distinct(self):
        end=5.+5.329070518200751e-15
        s=station_distances(end,.125,4030400)
        self.assertEqual(len(s),41); self.assertEqual(s[-1],end)
        self.assertTrue((np.diff(s)>.12499).all())
        np.testing.assert_equal(station_distances(.013,.125,4030400),[0,.013])
        self.assertEqual(len(station_distances(5.0001,.125,4030400)),42)
