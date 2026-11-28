"""Case 1 local boulder patterns and nominal terrain-following poses, without vehicle dynamics."""
import argparse
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from shapely.geometry import LineString, Polygon

from original_case1 import target
from original_surface import core
from prepare_spacing import DOCS, LocalTerrain, RayTerrain, Subcells, digest, read, reference_stations, save_json, support_polygon
from whole_map_study import PLANNER, PREVIOUS, SURFACE

CFG=DOCS/"missions/case1_t3_boulder.json"
OUT=DOCS/"results/case1_t3_boulder"
MISSION=DOCS/"missions/case1_t1_rov_lass_exterior.json"
T2=DOCS/"missions/t2_rov_lass.study.json"
ELLIPSE=PREVIOUS/"refit/O_inventory.json"


class Curve:
    """Arc-length sampling: works for a straight spoke or sampled smooth spiral."""
    def __init__(self,xy):
        self.xy=np.asarray(xy)
        self.s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(self.xy,axis=0),axis=1))]
        self.length=self.s[-1]
        if np.any(np.diff(self.s)<=0):raise ValueError("Zero-length curve interval")
    def sample(self,step):
        q=np.linspace(0,self.length,1+int(np.ceil(self.length/step)))
        return np.column_stack([np.interp(q,self.s,v) for v in self.xy.T])
    def heading(self,u):
        d=np.diff(self.xy,axis=0);angle=np.unwrap(np.arctan2(d[:,1],d[:,0]))
        return np.interp(u*self.length,(self.s[:-1]+self.s[1:])/2,angle)


class Boulder:
    def __init__(self,summit,ellipse,cfg):
        self.summit=np.array(summit);self.center=np.array(ellipse["center"])
        self.radii=np.array(ellipse["radii"])+cfg["outline_padding_m"]
        a=ellipse["angle"];self.R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
        self.gate=self.rim(-np.pi/2)+[0,-cfg["gate_outside_outline_m"]]
        self.poly=Polygon(self.rim(np.linspace(0,2*np.pi,721)))
    def rim(self,theta):
        """Intersect a ray from the measured peak with the (off-center) fitted ellipse."""
        d=np.stack((np.cos(theta),np.sin(theta)),axis=-1)
        v=(d@self.R)/self.radii;c=((self.summit-self.center)@self.R)/self.radii
        if c@c>=1:raise ValueError("Summit outside planning ellipse")
        a=(v*v).sum(axis=-1);b=v@c
        dist=(-b+np.sqrt(b*b+a*(1-c@c)))/a
        return self.summit+dist[...,None]*d


def geometry(name,density,b,cfg):
    surveys=[]
    if name.startswith("strips"):
        angle=np.radians(float(name.split("_")[1]))
        axis=np.array([np.sin(angle),np.cos(angle)]);normal=np.array([-axis[1],axis[0]])
        proj=(np.array(b.poly.exterior.coords)-b.center)@normal
        for i in range(int(density)):
            q=b.center+normal*(proj.min()+(i+.5)*np.ptp(proj)/density)
            span=2*b.radii.max()
            cut=LineString([q-span*axis,q+span*axis]).intersection(b.poly)
            surveys.append((np.array(cut.coords)[::1 if i%2==0 else -1],None))
    elif name=="radial":
        for i in range(int(density)):
            theta=-np.pi/2+2*np.pi*i/density
            base=b.rim(theta);pair=i//2
            # A pair turns near the summit at the same fractional radius.
            # Thin rays progressively inward; the first pair reaches the peak.
            fraction=0. if pair==0 else 1./(2*(pair & -pair))
            tip=b.summit+fraction*(base-b.summit)
            xy=np.array([base,tip]) if i%2==0 else np.array([tip,base])
            surveys.append((xy,theta+np.pi))
    elif name=="spiral":
        u=np.linspace(0,1,1+int(np.ceil(2*np.pi*b.radii.max()*density/.025)))
        theta=-np.pi/2+2*np.pi*density*u
        frac=1-(1-cfg["spiral_inner_fraction"])*u
        surveys.append((b.summit+(b.rim(theta)-b.summit)*frac[:,None],"inward"))
    else:raise ValueError(name)
    # Choose either strip traversal from the same gate. Do not choose by score.
    if name.startswith("strips"):
        a=sum(np.linalg.norm(v-b.gate) for v in (surveys[0][0][0],surveys[-1][0][-1]))
        bcost=sum(np.linalg.norm(v-b.gate) for v in (surveys[0][0][-1],surveys[-1][0][0]))
        if bcost<a:surveys=[(p[::-1],h) for p,h in surveys]
    pieces=[];pt=b.gate
    for xy,face in surveys:
        if np.linalg.norm(pt-xy[0])>1e-7:pieces.append(("transfer",Curve([pt,xy[0]]),None))
        pieces.append(("survey",Curve(xy),face));pt=xy[-1]
    if np.linalg.norm(pt-b.gate)>1e-7:pieces.append(("return",Curve([pt,b.gate]),None))
    return pieces


def replay(pieces,env,b):
    m,profile,geo,settings=env.mission,env.profile,env.geometry,env.settings
    off=m["survey"]["nominal_offset_m"];speed=m["survey"]["nominal_speed_mps"]
    gate_z=float(env.grid.elevation(*b.gate))+off
    nodes=[np.array([[*b.gate,gate_z,0.,0.]])];legs=[];kinds=[];valid=[]
    def add(arr,leg,kind,ok):
        if not np.allclose(nodes[-1][-1,:3],arr[0,:3],atol=1e-6,rtol=0):
            raise ValueError("Discontinuous XYZ")
        nodes.append(arr[1:]);legs.extend([leg]*(len(arr)-1));kinds.extend([kind]*(len(arr)-1));valid.extend(ok)
    def pivot(h):
        last=nodes[-1][-1];delta=np.angle(np.exp(1j*(h-last[3])))
        if abs(delta)<1e-9:return
        n=int(np.ceil(abs(np.degrees(delta))/2))
        arr=np.tile(last,(n+1,1));arr[:,3]+=np.linspace(0,delta,n+1)
        add(arr,-1,"pivot",np.ones(n,bool))
    for i,(kind,curve,face) in enumerate(pieces):
        def yaw(s,xy,h,k):
            if face=="inward":return np.unwrap(np.arctan2(b.summit[1]-xy[:,1],b.summit[0]-xy[:,0]))
            return np.full_like(h,face) if face is not None else h
        st=reference_stations([SimpleNamespace(kind=kind,curve=curve)],env.terrain,env.rays,m,profile,geo,settings,yaw)
        xy=st["points"][:,:2];h=st["h"];beta=st["b"]
        z=env.grid.elevation(xy[:,0]+off*np.sin(beta)*np.cos(h),xy[:,1]+off*np.sin(beta)*np.sin(h))+off*np.cos(beta)
        if not np.all(np.isfinite(z)): raise ValueError("No DEM support on local path")
        pivot(h[0]);add(np.column_stack([xy,z,h,beta]),i if kind=="survey" else -1,kind,
                         st["eligible"][:-1]&st["eligible"][1:])
    pivot(0.)
    arr=np.concatenate(nodes);ds=np.linalg.norm(np.diff(arr[:,:3],axis=0),axis=1)
    return dict(xy=arr[:,:2],z=arr[:,2],heading=arr[:,3],pitch=arr[:,4],s=np.r_[0,np.cumsum(ds)],
                t=np.r_[0,np.cumsum(ds/speed)],supported=np.array(valid),
                acquisition_leg=np.array(legs),kind=np.array(kinds))


def main(out):
    from speed_study.run import Surface
    # The historical clearance helper imports speed_study/run by its short name.
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"speed_study"))
    from clearance import bounds
    out.mkdir(parents=True,exist_ok=False)
    cfg=read(CFG);grid=Surface(SURFACE/"screen_grid.tif")
    area=target(read(PREVIOUS/"transfer/native/global_route.json"))
    terrain=LocalTerrain(grid.z,grid.affine,grid.target.astype(bool),area)
    _,seed=core(SURFACE/"regions",grid.z.shape)
    ell=next(p["curve"] for p in read(ELLIPSE)["pieces"] if p["kind"]=="orbit")
    b=Boulder([seed.seed_east_m,seed.seed_north_m],ell,cfg)
    m=read(MISSION);m["route"]["entry_payload_tilt_deg"]=0.
    profilefile=MISSION.parent/m["equipment_profile"]["path"];geofile=MISSION.parent/m["study_geometry"]["path"]
    vehiclefile=PLANNER/"config/shared/equipment/vehicles/rov_lass.json";vehicle=read(vehiclefile)
    hullfile=vehiclefile.parent/vehicle["hull_geometry_file"]["value"];hull=read(hullfile)
    settingsfile=DOCS/"missions/case1_t1_multibeam_screen.json";profile=read(profilefile)
    joint=vehicle["mounting"]["joint"];tilt=profile["mounting"]["nominal_pose_model"]["payload_tilt"]
    tilt.update(limits_deg=joint["angle_limits_deg"]["value"],maximum_tilt_rate_deg_s=joint["max_rate_deg_s"]["value"])
    env=SimpleNamespace(grid=grid,terrain=terrain,rays=RayTerrain(terrain),mission=m,profile=profile,
                         geometry=read(geofile),settings=dict(read(settingsfile),station_step_m=.125))
    support=support_polygon(grid.rect.astype(bool),grid.affine,area)
    sub=Subcells(grid,2); budget=cfg["local_3d_travel_budget_m"]
    study={}
    for name in [*(f"strips_{i:03d}" for i in cfg["strip_bearings_from_north_deg"]),"spiral","radial"]:
        levels=range(2,65,2) if name=="radial" else (np.arange(1,16.1,.25) if name=="spiral" else range(1,65))
        for density in reversed(levels):
            pieces=geometry(name,float(density),b,cfg)
            if sum(c.length for _,c,_ in pieces)>budget:continue
            r=replay(pieces,env,b)
            if r["s"][-1]<=budget:break
        else:raise ValueError("No complete local route within budget")
        np.testing.assert_allclose(r["xy"][[0,-1]],[b.gate,b.gate],atol=1e-7,rtol=0)
        if not area.covers(LineString(r["xy"])):raise ValueError("Left AOI")
        _,_,required,physical=bounds(grid,r["xy"],r["heading"],support,vehicle,hull)
        robust=sub.clearance(np.column_stack([r["xy"],r["z"]]),r["heading"],vehicle,hull,True)
        witness=r["z"]<required
        if (witness&(robust>0)).any():raise ValueError("Contradictory clearance screens")
        r["state"]=np.select([witness,~np.isfinite(robust),robust>0],[1,2,3],default=4)
        ds=np.diff(r["s"]);w=(np.r_[0,ds]+np.r_[ds,0])/2
        d=out/name;d.mkdir();np.savez_compressed(d/"path.npz",**r)
        pd.DataFrame(dict(east_m=r["xy"][:,0],north_m=r["xy"][:,1],body_elevation_m=r["z"],
            yaw_ccw_east_deg=np.degrees(r["heading"]),sled_pitch_deg=np.degrees(r["pitch"]),
            kind=np.r_[r["kind"],r["kind"][-1:]],clearance_state=r["state"])).to_csv(d/"path.csv",index=False)
        study[name]=dict(density=float(density),distance_m=r["s"][-1],survey_m=ds[r["acquisition_leg"]>=0].sum(),
               non_acquisition_m=ds[r["acquisition_leg"]<0].sum(),margin_witness_m=w@witness,
               contact_witness_m=w@(r["z"]<physical),unknown_m=w@(r["state"]==2),bounded_m=w@(r["state"]==3),
               unsupported_first_hit_m=ds[~r["supported"]].sum())
        print(name,study[name],flush=True)
    inputs=[CFG,MISSION,ELLIPSE,profilefile,geofile,vehiclefile,hullfile,settingsfile,SURFACE/"screen_grid.tif",
            SURFACE/"regions/knoll_candidates.csv",SURFACE/"regions/knoll_cells.csv",Path(__file__)]
    save_json(out/"routes.json",dict(routes=study,gate_xy=b.gate.tolist(),summit_xy=b.summit.tolist(),
              planned_outline_radii_m=b.radii.tolist(),sources={str(p.resolve()):digest(p) for p in inputs}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,default=OUT)
    main(p.parse_args().out.resolve())
