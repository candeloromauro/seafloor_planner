"""Station-based evidence for the provisional box on the shared Case 1 route."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from rasterio.warp import transform_geom
import shapely
from shapely.geometry import shape

from run import DOCS, Surface, digest, read, write
from case1_route_support import horizontal_radius, support_polygon


def bounds(grid, xy, heading, support, vehicle, hull):
    """Compute terrain elevations relevant to nominal and bounded attitudes.

    An in-box DEM node is a witness, not a full minimum search. Conversely,
    bilinear terrain never exceeds its highest corner: include every node up
    to one cell diagonal beyond the enclosing disk to obtain an upper bound.
    Ambiguous cases are deliberately not forced into a pass/fail category.
    """
    margin=vehicle["minimum_hull_clearance_m"]["value"]
    half=np.array(hull["size_xyz_m"]["value"])/2
    center=np.array(hull["center_m"]["value"])
    axes={a["axis"]:a["tracking_tolerance"]["value"] for a in vehicle["axes"]}
    tracking=np.array([axes[k] for k in ("surge","sway","heave")])
    radius=horizontal_radius(vehicle,hull)
    attitude=2*np.linalg.norm(abs(center)+half+margin+tracking)*np.sin(np.deg2rad(axes["roll"]+axes["pitch"])/2)
    down=center[2]+half[2]+margin+tracking[2]+attitude
    points=shapely.points(xy)
    full=shapely.covers(support,points) & (shapely.distance(points,support.boundary)>radius)
    a=grid.affine; diag=np.hypot(a.a,a.e)
    reach=radius+diag
    ny,nx=grid.z.shape
    eligible_nodes=np.zeros((ny,nx),bool)
    for di,dj in [(0,0),(1,0),(0,1),(1,1)]:
        eligible_nodes[di:ny-1+di,dj:nx-1+dj] |= grid.rect[:-1,:-1].astype(bool)
    upper=np.full(len(xy),np.nan); witness=upper.copy(); physical=upper.copy()
    for n,((x,y),h) in enumerate(zip(xy,heading)):
        col,row=(~a)*(x,y)
        w=int(np.ceil(reach/min(a.a,-a.e)))+1
        i0,i1=max(0,int(row)-w),min(ny,int(row)+w+1)
        j0,j1=max(0,int(col)-w),min(nx,int(col)+w+1)
        if i0>=i1 or j0>=j1:continue
        dx=(a.c+(np.arange(j0,j1)+.5)*a.a-x)[None,:]
        dy=(a.f+(np.arange(i0,i1)+.5)*a.e-y)[:,None]
        valid=eligible_nodes[i0:i1,j0:j1]
        z=grid.z[i0:i1,j0:j1]
        f=dx*np.cos(h)+dy*np.sin(h)-center[0]
        right=dx*np.sin(h)-dy*np.cos(h)-center[1]
        for dst,mask in [(upper,dx**2+dy**2<=reach**2),
                         (witness,(abs(f)<=half[0]+margin)&(abs(right)<=half[1]+margin)),
                         (physical,(abs(f)<=half[0])&(abs(right)<=half[1]))]:
            ok=mask&valid
            if ok.any():dst[n]=z[ok].max()
    # Values are minimum sensor elevations to clear the terrain. The robust
    # threshold includes the clearance margin exactly once.
    return full,upper+down,witness+center[2]+half[2]+margin,physical+center[2]+half[2]


def run(planner,study,run_dir,out):
    out.mkdir(parents=True,exist_ok=False)
    grid=Surface(study/"screen_grid.tif")
    st=pd.read_csv(study/"step_0.125/stations.csv")
    route=read(study/"route/global_route.json")
    poly=planner/"examples/Case1/mission_aoi.geojson"
    area=shape(transform_geom(route["configuration"]["polygon_crs"],grid.crs,read(poly)["features"][0]["geometry"]))
    sup=support_polygon(grid.rect.astype(bool),grid.affine,area)
    vehicle_path=planner/"config/shared/equipment/vehicles/rov_lass.json"
    vehicle=read(vehicle_path); box=(vehicle_path.parent/vehicle["hull_geometry_file"]["value"]).resolve()
    hull=read(box)
    xy=st[["east_m","north_m"]].to_numpy();h=st.heading_rad.to_numpy();s=st.s_m.to_numpy()
    full,robust,nominal,bare=bounds(grid,xy,h,sup,vehicle,hull)
    mission_path=DOCS/"missions/case1_t1_rov_lass_exterior.json"
    d=read(mission_path)["survey"]["nominal_offset_m"]
    files=[poly,box,vehicle_path,study/"screen_grid.tif",study/"step_0.125/stations.csv",study/"route/global_route.json",
           mission_path,Path(__file__),Path(__file__).parents[1]/"case1_route_support.py"]
    rows=[]
    for source in sorted(run_dir.glob("*_schedule.npz")):
        files.append(source)
        name=source.name.removesuffix("_schedule.npz")
        with np.load(source) as data:
            if not (np.array_equal(data["s"],s) and np.array_equal(data["xy"],xy)):
                raise ValueError("Mismatched clearance and survey geometry")
            beta=data["pitch"]
        x,y=xy.T; off=d*np.sin(beta)
        z=grid.elevation(x+off*np.cos(h),y+off*np.sin(h))+d*np.cos(beta)
        known=np.isfinite(grid.elevation(x,y)) & np.isfinite(z)
        in_model=full & known
        bounded_pass=in_model & (z>robust)
        violation=known & (z<nominal)
        contact=known & (z<bare)
        if np.any(bounded_pass & violation):raise AssertionError("Conflicting clearance bounds")
        labels=np.select([violation,~in_model,bounded_pass],[1,2,3],default=4)
        np.savez_compressed(out/(name+".npz"),state=labels,robust_lower_margin_m=np.where(in_model,z-robust,np.nan),
                            witness_margin_m=np.where(known,z-nominal,np.nan))
        for stride in (1,2,4):
            ids=np.unique(np.r_[np.arange(0,len(s),stride),len(s)-1])
            ds=np.diff(s[ids]); weights=np.r_[ds[0],ds[1:]+ds[:-1],ds[-1]]/2
            def distance(mask):return float(weights@mask[ids].astype(float))
            rows.append(dict(arm=name,nominal_step_m=.125*stride,route_m=weights.sum(),
                    bounded_pass_m=distance(labels==3),nominal_violation_m=distance(labels==1),
                    unknown_m=distance(labels==2),inconclusive_m=distance(labels==4),
                    nominal_bare_box_witness_m=distance(contact),
                    minimum_witness_reserve_m=float(np.nanmin(np.where(known[ids],(z-nominal)[ids],np.nan))),
                    lower_bound_minimum_supported_reserve_m=float(np.min((z-robust)[ids][in_model[ids]]))))
    if not rows:raise ValueError("No completed speed schedules")
    pd.DataFrame(rows).to_csv(out/"clearance.csv",index=False)
    write(out/"inputs.json",{str(f):digest(f) for f in files})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--planner",type=Path,required=True);p.add_argument("--run-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    a=p.parse_args();run(a.planner,a.study,a.run_dir,a.out)
