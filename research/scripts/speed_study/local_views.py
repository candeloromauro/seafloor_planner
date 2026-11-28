"""Test alternative 3 m looks at the same target, not independent 'better' terrain."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from rasterio.warp import transform_geom
from shapely.geometry import shape

from run import DOCS,Surface,LocalTerrain,read,write,digest
from multibeam_geometry import fan_basis,footprint_axes,RayTerrain,HIT
from clearance import bounds
from case1_route_support import support_polygon
from box_cells import Subcells


def run(planner,study,parent,out):
    out.mkdir(parents=True,exist_ok=False)
    grid=Surface(study/"screen_grid.tif")
    poly=planner/"examples/Case1/mission_aoi.geojson"
    cfg=read(study/"route/global_route.json")["configuration"]
    area=shape(transform_geom(cfg["polygon_crs"],grid.crs,read(poly)["features"][0]["geometry"]))
    support=support_polygon(grid.rect.astype(bool),grid.affine,area)
    rays=RayTerrain(LocalTerrain(grid.z,grid.affine,grid.target.astype(bool),area))
    model=read(study/"acoustic_model.json")
    vehicle_file=planner/"config/shared/equipment/vehicles/rov_lass.json"
    vehicle=read(vehicle_file); box=(vehicle_file.parent/vehicle["hull_geometry_file"]["value"]).resolve()
    hull=read(box)
    mission_file=DOCS/"missions/case1_t1_rov_lass_exterior.json"
    mission=read(mission_file); d=mission["survey"]["nominal_offset_m"]
    profile_file=(mission_file.parent/mission["equipment_profile"]["path"]).resolve()
    tilt=read(profile_file)["mounting"]["nominal_pose_model"]["payload_tilt"]["limits_deg"]
    max_view=read(DOCS/"missions/case1_t1_multibeam_screen.json")["maximum_view_tilt_deg"]
    source=parent/"targeted_schedule.npz"
    with np.load(source) as s: xy=s["xy"];beta=s["pitch"]; stations=s["s"]
    with np.load(parent/"clearance/targeted.npz") as data:
        witness=data["witness_margin_m"]
    st=pd.read_csv(study/"step_0.125/stations.csv")
    h0=st.heading_rad.to_numpy()
    aim=xy+d*np.sin(beta)[:,None]*np.column_stack((np.cos(h0),np.sin(h0)))
    z0=grid.elevation(*aim.T)
    ids=np.flatnonzero((witness<0)&(st.kind=="survey")&np.isfinite(z0))
    # One case per distinct target DEM bin, chosen deterministically by the
    # worst original nominal margin. These are deliberately difficult cases.
    a=grid.affine
    i=np.floor((aim[ids,1]-a.f)/a.e).astype(int)
    j=np.floor((aim[ids,0]-a.c)/a.a).astype(int)
    targets=pd.DataFrame(dict(id=ids,bin=i*grid.z.shape[1]+j,w=witness[ids])).sort_values(
        ["w","id"]).drop_duplicates("bin")
    rows=[]
    subcells=Subcells(grid)
    for _,item in targets.iterrows():
        k=int(item.id)
        # Nest two angular grids in one replay (include actual LASS angle).
        tilts=np.arange(np.ceil(max(-max_view,tilt[0])/5)*5,min(max_view,tilt[1])+1e-9,5.)
        offsets=np.arange(0,360,15)
        yaw_deg,b_deg=np.meshgrid(offsets,np.unique(np.r_[tilts,np.rad2deg(beta[k])]))
        yaw_deg=yaw_deg.ravel();b_deg=b_deg.ravel();h=h0[k]+np.deg2rad(yaw_deg);b=np.deg2rad(b_deg)
        _,right,bore,along,_,_=fan_basis(h,b,np.array([0.]))
        aim3=np.r_[aim[k],z0[k]]
        origins=aim3-d*bore
        ranges,_,normals,state=rays.trace(origins,bore,d+1e-5)
        visible=(state==HIT)&(abs(ranges-d)<1e-4)
        major,minor=footprint_axes(ranges,bore,normals,along,right,np.deg2rad(model["beamwidth_deg"]))
        acoustic=visible&(major<=model["footprint_limits_m"][0])&(minor<=model["footprint_limits_m"][1])
        full,robust,_,_=bounds(grid,origins[:,:2],h,support,vehicle,hull)
        reserve=origins[:,2]-robust
        viable=acoustic & full & (reserve>0)
        indices=np.flatnonzero(acoustic)
        refined={}
        for key,uncertain in [("nominal",False),("bounded",True)]:
            clearance=np.full(len(b),np.nan)
            clearance[indices]=subcells.clearance(origins[indices],h[indices],vehicle,hull,uncertain)
            refined[key]=clearance
        for dh,db in [(30,10),(15,5)]:
            subset=(yaw_deg%dh==0)&(np.isclose(b_deg,np.rad2deg(beta[k]))|np.isclose(b_deg%db,0))
            for arm,mask in [("same_heading",subset&(yaw_deg==0)),("free_heading",subset)]:
                good=np.flatnonzero(viable&mask)
                robust_poses=np.flatnonzero(mask&(refined["bounded"]>0))
                shift=np.linalg.norm(origins[:,:2]-xy[k],axis=1)
                best=good[np.argmin(shift[good])] if len(good) else None
                rows.append(dict(route_s_m=stations[k],target_bin=int(item.bin),east_m=aim[k,0],
                                 north_m=aim[k,1],old_margin_m=witness[k],heading_step_deg=dh,
                                 tilt_step_deg=db,arm=arm,tested=mask.sum(),passing=len(good),
                                 central_acoustic_passing=int((mask&acoustic).sum()),
                                 nominal_box_passing=int((mask&(refined["nominal"]>0)).sum()),
                                 uncertain_box_passing=len(robust_poses),
                                 min_refined_shift_m=shift[robust_poses].min() if len(robust_poses) else np.nan,
                                 min_xy_shift_m=shift[best] if best is not None else np.nan,
                                 new_heading_offset_deg=((yaw_deg[best]+180)%360-180) if best is not None else np.nan,
                                 new_tilt_deg=b_deg[best] if best is not None else np.nan,
                                 new_reserve_m=reserve[best] if best is not None else np.nan))
    df=pd.DataFrame(rows)
    df.to_csv(out/"target_views.csv",index=False)
    summary=df.assign(solved=df.passing>0,nominal=df.nominal_box_passing>0,bounded=df.uncertain_box_passing>0,
                      acoustic=df.central_acoustic_passing>0).groupby(["heading_step_deg","tilt_step_deg","arm"]).agg(
         targets=("solved","count"),with_admissible_pose=("solved","sum"),tested_poses=("tested","sum"),
         nominal_box=("nominal","sum"),bounded_box=("bounded","sum"),acoustic_only=("acoustic","sum"),
         median_min_refined_shift_m=("min_refined_shift_m","median")).reset_index()
    summary.to_csv(out/"view_summary.csv",index=False)
    files=[box,vehicle_file,mission_file,profile_file,poly,source,parent/"clearance/targeted.npz",
           study/"screen_grid.tif",study/"acoustic_model.json",study/"step_0.125/stations.csv",Path(__file__),
           Path(__file__).with_name("box_cells.py"),Path(__file__).with_name("clearance.py")]
    write(out/"inputs.json",dict(inputs={str(f):digest(f) for f in files},witness_survey_stations=len(ids),
          unique_target_bins=len(targets),scope="One alternative central ray at 3m; robust static box and footprint only. No path, neighbor pings, energy or complete product qualification."))
    print(summary.to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("planner","run-dir","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    a=p.parse_args();run(a.planner,a.study,a.run_dir,a.out)
