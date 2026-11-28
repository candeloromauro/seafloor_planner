"""Timed multibeam speed experiment. See protocol.json for the frozen design."""

import argparse
import ctypes as ct
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import transform_geom
from scipy import ndimage as ndi
from scipy.optimize import brentq
import shapely
from shapely.geometry import shape

HERE = Path(__file__).resolve().parent
DOCS = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from case1_visibility import VisibilityBounds, reachable_envelope
from case1_route_report import LocalTerrain


def read(path):
    return json.loads(path.read_text())


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ramp(s, limits, acceleration):
    """Fastest profile below each requested speed, bounded in both directions."""
    if acceleration <= 0 or np.any(np.diff(s)<=0) or np.any(limits<=0):
        raise ValueError("Invalid speed limits, acceleration or station grid")
    sq = limits**2
    increments = 2*acceleration*np.diff(s)
    for i,delta in enumerate(increments):
        sq[i+1] = min(sq[i+1],sq[i]+delta)
    for i in reversed(range(len(increments))):
        sq[i] = min(sq[i],sq[i+1]+increments[i])
    return np.sqrt(sq)


class Surface:
    def __init__(self, path):
        with rasterio.open(path) as ds:
            self.affine = ds.transform
            self.z = np.ascontiguousarray(ds.read(1),dtype=float)
            self.target, self.rect = [np.ascontiguousarray(ds.read(i),dtype=np.uint8) for i in (2,3)]
            self.crs = ds.crs
            assert ds.descriptions==("elevation_m","target_bin","supported_interpolation_rectangle")

    def elevation(self, x, y):
        a=self.affine
        u,v=(x-a.c)/a.a-.5,(y-a.f)/a.e-.5
        j,i=np.floor(u).astype(int),np.floor(v).astype(int)
        ny,nx=self.z.shape
        ok=(j>=0)&(i>=0)&(j<nx-1)&(i<ny-1)
        j,i=np.clip(j,0,nx-2),np.clip(i,0,ny-2)
        u,v=u-j,v-i
        z=self.z
        value=(1-v)*((1-u)*z[i,j]+u*z[i,j+1])+v*((1-u)*z[i+1,j]+u*z[i+1,j+1])
        return np.where(ok & (self.rect[i,j]!=0),value,np.nan)


class Native:
    def __init__(self, project, out):
        library=out/"pulse_replay.so"
        command=["c++","-std=c++17","-O3","-fPIC","-shared","-I"+str(project/"acquisition/include"),
                 str(HERE/"ping_replay.cpp"),str(project/"acquisition/src/ray_surface.cpp"),"-o",str(library)]
        subprocess.run(command,check=True)
        self.fn=ct.CDLL(str(library.resolve())).pulse_replay
        doubles=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        mask=np.ctypeslib.ndpointer(dtype=np.uint8,flags="C_CONTIGUOUS")
        self.fn.argtypes=[ct.c_int,ct.c_int,doubles,doubles,mask,mask,ct.c_int,doubles,ct.c_int,doubles,doubles]
        self.fn.restype=ct.c_int

    def replay(self, grid, poses, model, standoff, tol):
        a=grid.affine
        params=np.array([*model["sector_deg"],*model["beamwidth_deg"],*model["range_m"],
                         *model["footprint_limits_m"],*model["sampling_limits_m"],standoff,tol])
        result=np.full((*grid.z.shape,6),np.inf)
        result[:,:,0]=0
        code=self.fn(*grid.z.shape,np.array([a.c,a.f,a.a,a.e]),grid.z,grid.target,grid.rect,
                     model["beams"],params,len(poses),np.ascontiguousarray(poses,dtype=float),result)
        if code:
            raise RuntimeError("Native timed ping replay failed")
        return result


class Experiment:
    def __init__(self, planner, study, out, pose_step=.125):
        self.cfg=cfg=read(HERE/"protocol.json")
        self.out=out
        self.model=read(study/"acoustic_model.json")
        self.grid=grid=Surface(study/"screen_grid.tif")
        self.native=Native(planner,out)
        self.base=cfg["nominal_speed_mps"]
        self.slow=cfg["slow_speed_mps"]
        station_path=study/f"step_{pose_step:g}/stations.csv"
        extra_sources=[]
        if station_path.exists():
            st=pd.read_csv(station_path)
        else:
            # Rebuild the finer pose grid from the analytic route; interpolating
            # old pitch or labels would not be a genuine discretization check.
            from case1_route_report import read_pieces,sample_pieces
            manifest=read(study/"study.json")["sources"]
            curve_file=next(Path(k) for k in manifest if k.endswith("/src/route_curves.py"))
            extra_sources=[curve_file,curve_file.with_name("fermat_connectors.py")]
            if any(digest(f)!=manifest[str(f)] for f in extra_sources):
                raise ValueError("Published curve evaluator changed")
            sys.path.insert(0,str(curve_file.parents[1]))
            lookup=read(DOCS/"missions/case1_t1_multibeam_screen.json")["curve_lookup_step_m"]
            points,heading,kinds=sample_pieces(read_pieces(read(study/"route/global_route.json")),lookup)
            arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(points,axis=0),axis=1))]
            s=np.r_[np.arange(0,arc[-1],pose_step),arc[-1]]
            st=pd.DataFrame(dict(s_m=s,east_m=np.interp(s,arc,points[:,0]),north_m=np.interp(s,arc,points[:,1]),
                            heading_rad=np.interp(s,arc,np.unwrap(heading)),kind=kinds[np.searchsorted(arc,s)],
                            pitch_rad=np.nan))
            station_path=out/"pose_grid.csv"
            st.drop(columns="pitch_rad").to_csv(station_path,index=False)
        self.s=st.s_m.to_numpy()
        self.xy=st[["east_m","north_m"]].to_numpy()
        self.h=np.unwrap(st.heading_rad.to_numpy())
        self.survey=(st.kind=="survey").to_numpy()
        self.saved_pitch=st.pitch_rad.to_numpy()
        mission_path=DOCS/"missions/case1_t1_rov_lass_exterior.json"
        mission=read(mission_path)
        profile=read((mission_path.parent/mission["equipment_profile"]["path"]).resolve())
        geometry=read((mission_path.parent/mission["study_geometry"]["path"]).resolve())
        vehicle_path=planner/"config/shared/equipment/vehicles/rov_lass.json"
        vehicle=read(vehicle_path)
        low,high=next(a["acceleration_limits"]["value"] for a in vehicle["axes"] if a["axis"]=="surge")
        self.accel=min(-low,high)
        settings=read(DOCS/"missions/case1_t1_multibeam_screen.json")
        study_route=read(study/"route/global_route.json")
        poly=planner/"examples/Case1/mission_aoi.geojson"
        area=shape(transform_geom(study_route["configuration"]["polygon_crs"],grid.crs,
                                  read(poly)["features"][0]["geometry"]))
        self.standoff=mission["survey"]["nominal_offset_m"]
        self.tol=mission["survey"]["offset_tracking_tolerance_m"]
        tilt=profile["mounting"]["nominal_pose_model"]["payload_tilt"]
        self.rate=tilt["maximum_tilt_rate_deg_s"]*settings["schedule_slew_fraction"]
        self.initial=read(study/"gate_on_simplified_surface.json")["initial_lass_tilt_deg"]
        self.terrain=LocalTerrain(grid.z,grid.affine,grid.target.astype(bool),area)
        self.fit=geometry["terrain_normal"]
        step=np.median(np.diff(self.s))
        points=shapely.points(self.xy)
        self.interior=np.isfinite(grid.elevation(*self.xy.T)) & (shapely.distance(points,area.boundary)>
                                    self.standoff+np.hypot(grid.affine.a,grid.affine.e))
        bounds=VisibilityBounds(self.terrain,self.standoff,step,settings["curve_lookup_step_m"],
                  study_route["configuration"]["min_turn_radius_m"],settings["visibility_derivative_margin_fraction"],
                  settings["maximum_view_tilt_deg"],profile["vehicle"]["nominal_planning_envelope"]["minimum_hull_clearance_m"])
        self.limits=np.zeros((len(st),2))
        for i in np.flatnonzero(self.interior):
            self.limits[i]=bounds.at(self.xy[i],self.h[i],tilt["limits_deg"])
        # Leave room for speed ramps before any exterior interval. All
        # candidate clocks therefore make identical unsupported-transit assumptions.
        ramp_length=(self.base**2-self.slow**2)/(2*self.accel)
        self.allowed=ndi.binary_erosion(self.survey & self.interior,
                                  iterations=max(1,int(np.ceil(ramp_length/step))+1))
        self.axis=np.column_stack((np.cos(self.h),np.sin(self.h)))
        self.core=np.zeros_like(grid.target,dtype=bool)
        peaks=pd.read_csv(study/"regions/knoll_candidates.csv")
        selected=peaks.loc[peaks.status=="selected","id"]
        cells=pd.read_csv(study/"regions/knoll_cells.csv").query("layer=='core'")
        cells=cells[cells.id.isin(selected)]
        self.core[cells.row,cells.col]=True
        files=[poly,study/"screen_grid.tif",study/"acoustic_model.json",study/"route/global_route.json",
               station_path,study/"gate_on_simplified_surface.json",
               study/"regions/knoll_cells.csv",study/"regions/knoll_candidates.csv",study/"regions/piece_labels.tif",
               study/"regions/piece_regions.csv",vehicle_path,mission_path,
               *[(mission_path.parent/mission[k]["path"]).resolve() for k in ("equipment_profile","study_geometry")],
               DOCS/"missions/case1_t1_multibeam_screen.json", HERE/"protocol.json",HERE/"run.py",
               HERE/"ping_replay.cpp",planner/"acquisition/src/ray_surface.cpp",planner/"acquisition/include/offline/acoustic.hpp",
               HERE.parent/"case1_visibility.py",HERE.parent/"resolve_case1_initial_pose.py",HERE.parent/"case1_route_report.py"]
        write(out/"manifest.json",dict(inputs={str(f):digest(f) for f in files+extra_sources},protocol=cfg,
                                       grid_m=grid.affine.a,study_acceleration_mps2=self.accel))

    def desired_pitch(self, xy, axis):
        normal,_=self.terrain.normal(xy,self.fit["radius_m"],self.fit["min_valid_samples"])
        return np.rad2deg(np.arctan2(normal[:2]@axis,-normal[2]))

    def schedule(self, speed, slow_mask, fixed_pitch=False):
        s=self.s
        v=ramp(s,np.where(slow_mask & self.allowed,speed,self.base),self.accel)
        ds=np.diff(s)
        # Conservative time available for sled rotation on the horizontal
        # projection. Climb only increases available time at a fixed 3-D speed.
        horizontal_dt=2*ds/(v[1:]+v[:-1])
        clock=np.r_[0,np.cumsum(horizontal_dt)]
        if fixed_pitch:
            pitch=self.saved_pitch
        else:
            lo,hi=reachable_envelope(clock,*self.limits.T,self.rate,self.initial,self.initial)
            beta=np.empty(len(s)); beta[0]=self.initial
            for i in range(1,len(s)):
                desired=0.
                if self.interior[i]:
                    xy=self.xy[i]+self.standoff*np.sin(np.deg2rad(beta[i-1]))*self.axis[i]
                    desired=self.desired_pitch(xy,self.axis[i])
                change=self.rate*horizontal_dt[i-1]
                beta[i]=np.clip(desired,max(lo[i],beta[i-1]-change),min(hi[i],beta[i-1]+change))
            pitch=np.deg2rad(beta)
        z=self.height(*self.xy.T,self.h,pitch)
        supported=np.isfinite(np.diff(z))
        dist=np.where(supported,np.hypot(ds,np.diff(z)),ds)
        dt=2*dist/(v[:-1]+v[1:])
        if np.any((~supported)&((v[:-1]<self.base-1e-9)|(v[1:]<self.base-1e-9))):
            raise ValueError("Speed budget depends on unspecified exterior motion")
        t=np.r_[0,np.cumsum(dt)]
        return dict(v=v,pitch=pitch,t=t,dist=dist,dt=dt,supported=supported,
                    max_slew=float(np.max(np.abs(np.rad2deg(np.diff(pitch)))/dt)),
                    max_accel=float(np.max(np.abs(np.diff(v))/dt)))

    def height(self,x,y,h,b):
        """Rebuild central-ray standoff; never interpolate across missing depths."""
        off=self.standoff*np.sin(b)
        bottom=self.grid.elevation(x+off*np.cos(h),y+off*np.sin(h))
        return np.where(np.isfinite(self.grid.elevation(x,y)),bottom+self.standoff*np.cos(b),np.nan)

    def pulses(self,schedule,phase):
        t,v,dt=schedule["t"],schedule["v"],schedule["dt"]
        times=np.arange(phase,t[-1],1/self.model["ping_hz"])
        i=np.clip(np.searchsorted(t,times,side="right")-1,0,len(dt)-1)
        elapsed=times-t[i]
        frac=(v[i]*elapsed+.5*(v[i+1]-v[i])/dt[i]*elapsed**2)/schedule["dist"][i]
        s=self.s[i]+frac*(self.s[i+1]-self.s[i])
        x,y=[np.interp(s,self.s,c) for c in self.xy.T]
        h=np.interp(s,self.s,self.h)
        b=np.interp(s,self.s,schedule["pitch"])
        z=self.height(x,y,h,b)
        if "lift" in schedule:
            z+=np.interp(s,self.s,schedule["lift"])
        z[~schedule["supported"][i]]=np.nan
        survey=self.survey[i] & self.survey[i+1]
        return np.column_stack((s,x,y,z,h,b,survey))

    def evaluate(self,name,schedule,phase,acquisition_mask=None):
        pulses=self.pulses(schedule,phase)
        if acquisition_mask is not None:
            # Preserve the global clock and invalid-ping gaps. Both ends of
            # each interpolation interval must qualify for this attribution.
            i=np.clip(np.searchsorted(self.s,pulses[:,0],side="right")-1,0,len(self.s)-2)
            pulses[~(acquisition_mask[i]&acquisition_mask[i+1]),3]=np.nan
        result=self.native.replay(self.grid,pulses,self.model,self.standoff,self.tol)
        seen,best,_,_,dominant,foot=np.moveaxis(result,2,0)
        target=self.grid.target.astype(bool)
        passed=(best<=1)&target
        gap,_=ndi.label(target & ~passed,np.ones((3,3),int))
        counts=np.bincount(gap.ravel())[1:]
        bad=target & np.isfinite(best) & ~passed
        v,dt=schedule["v"],schedule["dt"]
        proxy=np.sum(dt*(v[:-1]+v[1:])*(v[:-1]**2+v[1:]**2)/4)
        row=dict(arm=name,phase=phase,pass_bins=int(passed.sum()),pass_pct=100*passed.sum()/target.sum(),
                 survey_pass=int(((result[:,:,2]<=1)&target).sum()),
                 scored_fail=int(bad.sum()),unknown=int((target&~np.isfinite(best)).sum()),
                 no_hit=int((target & (seen==0)).sum()),core_pass=int((passed&self.core).sum()),
                 core_n=int(self.core.sum()),core_footprint_impossible_in_scored_views=int(
                     (bad & self.core & (foot>1)).sum()),largest_gap_m2=(counts.max() if len(counts) else 0)*abs(self.grid.affine.a*self.grid.affine.e),
                 seconds=schedule["t"][-1],supported_seconds=dt[schedule["supported"]].sum(),pings=len(pulses),
                 horizontal_m_below_nominal=np.diff(self.s)[(v[:-1]+v[1:])/2<self.base-1e-8].sum(),
                 max_slew_deg_s=schedule["max_slew"],max_accel_mps2=schedule["max_accel"],cubic_speed_integral=proxy)
        print(f"{name:15s} phase={phase:.2f}  {row['pass_bins']} pass  {row['seconds']:.2f} s",flush=True)
        np.savez_compressed(self.out/f"{name}_{phase:g}.npz",observations=result)
        return row,result


def select_blocks(ex, fast, slow):
    # Count distinct recovered MAP bins, attributed to the actual sensor station
    # of their best survey observation (not to vehicle XY above the target).
    recover=(fast[:,:,1]>1)&(slow[:,:,2]<=1)
    s=slow[:,:,3][recover]
    allowed=ex.allowed[np.searchsorted(ex.s,s).clip(0,len(ex.s)-1)]
    width=ex.cfg["control_block_m"]
    block=(ex.s/width).astype(int)
    counts=np.bincount((s[allowed]/width).astype(int),minlength=block[-1]+1)
    return counts,block


def run(planner, study, out):
    out.mkdir(parents=True,exist_ok=False)
    ex=Experiment(planner,study,out)
    cfg=ex.cfg
    fast=ex.schedule(ex.base,ex.allowed)
    slow=ex.schedule(ex.slow,ex.allowed)
    print("Rebuilt baseline tilt max disagreement (deg):",
          np.rad2deg(np.max(abs(fast["pitch"]-ex.saved_pitch))),flush=True)
    metrics=[]
    def evaluate(name,sched,phase):
        row,result=ex.evaluate(name,sched,phase)
        metrics.append(row)
        pd.DataFrame(metrics).to_csv(out/"scores.csv",index=False)
        return result
    train=cfg["training_phase_s"]
    a=evaluate("uniform_fast",fast,train)
    b=evaluate("uniform_slow",slow,train)
    counts,block=select_blocks(ex,a,b)
    np.savetxt(out/"training_block_counts.csv",np.c_[np.arange(len(counts))*cfg["control_block_m"],counts],
               fmt=("%.3f","%d"),header="route_block_start_m,recovered_bins",delimiter=",",comments="")
    candidates={"uniform_fast":fast,"uniform_slow":slow}
    schedules={}
    def match(mask, target, name):
        def objective(speed):
            key=(name,speed)
            if key not in schedules:
                schedules[key]=ex.schedule(speed,mask)
            return schedules[key]["t"][-1]-target
        speed=brentq(objective,ex.slow,ex.base,xtol=1e-9)
        objective(speed)
        return schedules[name,speed],speed
    selection={}
    for label,threshold in [("targeted",cfg["minimum_recoverable_bins_per_block"]),
                            ("focused",cfg["sensitivity_minimum_bins_per_block"])]:
        mask=counts[block]>=threshold
        if not (mask & ex.allowed).any():
            raise RuntimeError(f"No selected intervals for {label}; training falsified this candidate")
        sched=ex.schedule(ex.slow,mask)
        uniform,rate=match(ex.allowed,sched["t"][-1],"uniform")
        candidates[label]=sched; candidates[label+"_matched"]=uniform
        selection[label]=dict(min_bins=threshold,blocks=int((counts>=threshold).sum()),
                              comparable_uniform_speed=rate,matched_error_s=uniform["t"][-1]-sched["t"][-1])
    # Terrain-only ablation: choose slowdown locations without any sonar returns.
    # Rank blocks by their parent planning piece's mean slope. Include enough
    # length to spend the targeted budget, then tune only its slowdown magnitude.
    with rasterio.open(study/"regions/piece_labels.tif") as ds:
        ids=np.array([int(v[0]) for v in ds.sample(ex.xy)])
    pieces=pd.read_csv(study/"regions/piece_regions.csv")
    slope=pd.Series(ids).map(pieces.set_index("id")["mean_slope_deg"]).fillna(0).to_numpy()
    allowed_ids=np.flatnonzero(ex.allowed)
    frame=pd.DataFrame({"block":block[allowed_ids],"slope":slope[allowed_ids]})
    ranks=frame.groupby("block").slope.mean().sort_values(ascending=False,kind="stable").index.to_numpy()
    target=candidates["targeted"]["t"][-1]
    n=selection["targeted"]["blocks"]
    while n<=len(ranks):
        mask=np.isin(block,ranks[:n])
        if ex.schedule(ex.slow,mask)["t"][-1]>=target:break
        if n==len(ranks):raise RuntimeError("Cannot match terrain arm budget")
        n=min(len(ranks),n+max(1,n//5))
    terrain,speed=match(mask,target,"terrain")
    candidates["terrain_only"]=terrain
    selection["terrain_only"]=dict(blocks=n,selected_ids=ranks[:n].tolist(),fitted_speed=speed,
                                  matched_error_s=terrain["t"][-1]-target)
    write(out/"selection.json",selection)
    for name,sched in candidates.items():
        np.savez_compressed(out/(name+"_schedule.npz"),s=ex.s,xy=ex.xy,**sched)
    for phase in cfg["evaluation_phases_s"]:
        for name,sched in candidates.items():
            evaluate(name,sched,phase)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--planner",type=Path,required=True)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    run(args.planner.resolve(),args.study.resolve(),args.out.resolve())
