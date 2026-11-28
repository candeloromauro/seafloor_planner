import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from affine import Affine

from run import Native, ramp, select_blocks
from lift import bounded_lift
from clearance import bounds
from box_cells import Subcells
from shapely.geometry import box


class TestStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.native=Native(Path.home()/"cpp_projects/seafloor_planner",Path(cls.tmp.name))
        cls.grid=SimpleNamespace(z=np.zeros((40,40)),rect=np.ones((40,40),np.uint8),
                                 target=np.ones((40,40),np.uint8),affine=Affine(1,0,0,0,-1,40))
        cls.model=dict(beams=3,sector_deg=[-.1,.1],beamwidth_deg=[1,.5],range_m=[1,10],
                       footprint_limits_m=[.10,.05],sampling_limits_m=[.05,.05])

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def ping_test(self,dx=.04,missing=False,z=3):
        poses=np.array([[i*dx,10.2+i*dx,20.2,z,0,0,1] for i in range(3)])
        if missing:poses[1,3]=np.nan
        return self.native.replay(self.grid,poses,self.model,3,.3)

    def test_real_ping_spacing_is_not_a_speed_label(self):
        for dx,ratio in [(.04,.8),(.06,1.2)]:
            r=self.ping_test(dx)
            self.assertAlmostEqual(r[:,:,1].min(),ratio,places=8)
            k=np.unravel_index(r[:,:,2].argmin(),r.shape[:2])
            self.assertAlmostEqual(r[k][3],dx)

    def test_unknown_ping_breaks_chain_and_long_standoff_gets_no_credit(self):
        broken=self.ping_test(missing=True)
        self.assertTrue(broken[:,:,0].any())
        self.assertFalse(np.isfinite(broken[:,:,1]).any())
        self.assertFalse(self.ping_test(z=3.5)[:,:,0].any())

    def test_ramps_and_gate_closure(self):
        s=np.linspace(0,10,101)
        v=ramp(s,np.where((s>4)&(s<6),.15,.2),.02)
        self.assertLessEqual(np.max(abs(np.diff(v*v))/(2*np.diff(s))),.020001)
        self.assertTrue(v[39]<.2 and v[61]<.2)
        reserve=np.ones_like(s);reserve[45:55]=-1;reserve[80:]=np.nan
        lift=bounded_lift(s,reserve,np.inf,.25)
        self.assertTrue(lift[0]==lift[-1]==0 and not lift[80:].any())
        self.assertLessEqual(np.max(abs(np.diff(lift))/np.diff(s)),.250001)

    def test_selection_uses_sensor_station_not_bin_xy(self):
        ex=SimpleNamespace(s=np.arange(11),allowed=np.ones(11,bool),cfg={"control_block_m":5})
        fast=np.full((2,2,6),np.inf);slow=fast.copy()
        fast[0,1,1]=.8
        slow[0,:,2]=.9;slow[0,:,3]=8.
        counts,_=select_blocks(ex,fast,slow)
        np.testing.assert_equal(counts,[0,1,0])

    def test_flat_bottom_hull_witness_and_upper_bound(self):
        axes=[dict(axis=k,tracking_tolerance={"value":0}) for k in ("surge","sway","heave","roll","pitch")]
        vehicle=dict(body_frame={"id":"body"},axes=axes,minimum_hull_clearance_m={"value":1})
        hull=dict(reference_frame="body",includes_payload_sweep=True,
                  size_xyz_m={"value":[4,2.5,3]},center_m={"value":[0,0,-1]})
        full,robust,nominal,bare=bounds(self.grid,np.array([[10.,10.],[.1,10.]]),np.array([0.,1.]),
                                       box(0,0,40,40),vehicle,hull)
        np.testing.assert_equal(full,[True,False])
        np.testing.assert_allclose(robust,1.5)
        np.testing.assert_allclose(nominal,1.5)
        np.testing.assert_allclose(bare,.5)
        self.assertTrue(1<nominal[0] and 1>bare[0])

    def test_oriented_box_bounds_shrink_with_subdivision_and_reject_missing(self):
        axes=[dict(axis=k,tracking_tolerance={"value":0}) for k in ("surge","sway","heave","roll","pitch","yaw")]
        vehicle=dict(axes=axes,minimum_hull_clearance_m={"value":1})
        hull=dict(size_xyz_m={"value":[4,2.5,3]},center_m={"value":[0,0,-1]})
        grid=SimpleNamespace(z=np.tile(np.arange(40)+.5,(40,1)),rect=self.grid.rect.copy(),affine=self.grid.affine)
        orig=np.array([[10.2,10,16],[10.2,10,16],[.2,10,16]])
        h=np.array([0,np.pi/2,0])
        exact=np.array([16-1.5-13.2,16-1.5-12.45])
        coarse=Subcells(grid,1).clearance(orig,h,vehicle,hull,False)
        fine=Subcells(grid,2).clearance(orig,h,vehicle,hull,False)
        self.assertTrue(np.all(fine[:2]<=exact+1e-10) and np.all(fine[:2]>=coarse[:2]))
        self.assertTrue(np.isnan(fine[2]))
        grid.rect[29,9]=0
        self.assertTrue(np.isnan(Subcells(grid).clearance(orig,h,vehicle,hull,False)).all())


if __name__=="__main__":
    unittest.main()
