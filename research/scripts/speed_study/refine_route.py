"""Replay all recorded heights against the orientation-specific box certificate."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from run import DOCS,Surface,read,write,digest
from box_cells import Subcells


def run(planner,study,path,out):
    out.mkdir(parents=True,exist_ok=False)
    surface=Surface(study/"screen_grid.tif")
    st=pd.read_csv(study/"step_0.125/stations.csv")
    h=st.heading_rad.to_numpy();s=st.s_m.to_numpy();xy=st[["east_m","north_m"]].to_numpy()
    origins=np.column_stack((xy,np.zeros(len(s))))
    path_v=planner/"config/shared/equipment/vehicles/rov_lass.json"
    vehicle=read(path_v);geom=(path_v.parent/vehicle["hull_geometry_file"]["value"]).resolve();hull=read(geom)
    mission_path=DOCS/"missions/case1_t1_rov_lass_exterior.json"
    d=read(mission_path)["survey"]["nominal_offset_m"]
    ds=np.diff(s);weights=np.r_[ds[0],ds[1:]+ds[:-1],ds[-1]]/2
    rows=[]
    for subdivision in [1,2]:
        sampler=Subcells(surface,subdivision)
        # Each threshold is a sensor elevation; reference XY/heading do not change.
        nom=-sampler.clearance(origins,h,vehicle,hull,False)
        robust=-sampler.clearance(origins,h,vehicle,hull,True)
        for arm in ["uniform_fast","targeted","targeted_matched","lift_capped","lift_clearance_first"]:
            lift_arm=arm.startswith("lift")
            ref="targeted" if lift_arm else arm
            sch=np.load(path/(ref+"_schedule.npz"))
            b=sch["pitch"]
            x,y=xy.T
            z=surface.elevation(x+d*np.sin(b)*np.cos(h),y+d*np.sin(b)*np.sin(h))+d*np.cos(b)
            z[~np.isfinite(surface.elevation(x,y))]=np.nan
            lift=np.load(path/"lift"/(arm+"_profile.npz"))["lift"] if lift_arm else 0.
            z+=lift
            witness=np.load(path/"clearance"/(ref+".npz"))["witness_margin_m"]+lift
            existing=np.isfinite(robust)&np.isfinite(z)
            bad=witness<0
            yes=z>robust
            if np.any(bad&yes):raise ValueError("Contradictory witness and sufficient bound")
            status=np.select([bad,~existing,yes],[1,2,3],default=4)
            rows.append(dict(arm=arm,subdivision=subdivision,nominal_pass_m=weights@(z>nom),
                    certified_under_bounds_m=weights@(status==3),nominal_violation_m=weights@bad,
                    unsupported_m=weights@(status==2),inconclusive_m=weights@(status==4)))
            if subdivision==2:
                np.savez_compressed(out/(arm+"_state.npz"),state=status)
    pd.DataFrame(rows).to_csv(out/"oriented_clearance.csv",index=False)
    write(out/"settings.json",dict(subdivisions=[1,2],source_sha256=digest(Path(__file__)),
        box_checker_sha256=digest(Path(__file__).with_name("box_cells.py")),vehicle_sha256=digest(path_v),
        hull_sha256=digest(geom),study="Level nominal and component-bounded oriented box, station-weighted distances, not continuous swept safety"))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("planner","run-dir","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    a=p.parse_args();run(a.planner,a.study,a.run_dir,a.out)
