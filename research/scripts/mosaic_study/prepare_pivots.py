"""Timed stop-turn-go ROV reference and ideal zero-duration-pivot counterfactual."""
import argparse
import copy
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pivot_routes import CASES, CONTROLS, DOCS, compose, native, read, save_json
from prepare_spacing import LocalTerrain, RayTerrain, Subcells, digest, reference_stations, support_polygon


def rest_clock(q, speed, accel):
    """Exact rest-to-rest triangular/trapezoidal time at cumulative distances or angles."""
    q=np.asarray(q)
    length=q[-1]
    if length<=0 or speed<=0 or accel<=0:
        raise ValueError("Positive travel, speed and acceleration required")
    peak=min(speed,np.sqrt(length*accel))
    ramp=peak*peak/(2*accel)
    duration=length/peak+peak/accel
    return np.where(q<ramp,np.sqrt(2*q/accel),
           np.where(q>length-ramp,duration-np.sqrt(2*np.maximum(0,length-q)/accel),
                    peak/accel+(q-ramp)/peak))


def motion_groups(pieces):
    """Only an explicit survey/through/survey sequence is flown without stopping."""
    i=0
    while i<len(pieces):
        j=i+1
        if pieces[i].kind=="through": raise ValueError("Unpaired crossing")
        while j<len(pieces) and pieces[j].kind=="through":
            if pieces[i].kind!="survey" or j+1==len(pieces) or pieces[j+1].kind!="survey":
                raise ValueError("Crossing must join two survey strokes")
            for a,b in zip(pieces[j-1:j+1],pieces[j:j+2]):
                u=a.curve.end-a.curve.start;v=b.curve.end-b.curve.start
                if (not np.allclose(a.curve.end,b.curve.start,rtol=0,atol=1e-7) or
                        np.linalg.norm(u/np.linalg.norm(u)-v/np.linalg.norm(v))>1e-6):
                    raise ValueError("Crossing must be continuous and forward-collinear")
            j+=2
        yield i,pieces[i:j]
        i=j


class Schedule:
    """Keep stationary poses in the same time series as movement, with interval-level camera labels."""
    def __init__(self,pt,heading,pitch):
        self.xy=[np.asarray(pt)[None,:]]
        self.h=[np.array([heading])]
        self.b=[np.array([pitch])]
        self.dt=[]; self.ideal=[]; self.leg=[]; self.kind=[]; self.events=[]

    def add(self,xy,h,b,dt,ideal,kind,leg=-1):
        if (not np.allclose(self.xy[-1][-1],xy[0],rtol=0,atol=1e-7) or
            abs(np.angle(np.exp(1j*(self.h[-1][-1]-h[0]))))>1e-6 or
            abs(self.b[-1][-1]-b[0])>1e-7):
            raise ValueError(f"Discontinuous pose before {kind}")
        if np.any(dt<=0) or np.any(ideal<0): raise ValueError("Invalid interval duration")
        self.xy.append(xy[1:]); self.h.append(h[1:]); self.b.append(b[1:])
        self.dt.append(dt); self.ideal.append(ideal)
        self.kind.append(np.full(len(dt),kind,dtype="U12")); self.leg.append(np.full(len(dt),leg))

    def pivot(self,target,rate,accel):
        heading=self.h[-1][-1]
        delta=np.angle(np.exp(1j*(target-heading)))
        if abs(delta)<1e-9: return
        if abs(self.b[-1][-1])>1e-7: raise ValueError("Pivot requires neutral sled")
        n=int(np.ceil(abs(np.rad2deg(delta))/2))
        angles=np.linspace(0,delta,n+1)
        elapsed=rest_clock(np.abs(angles),rate,accel)
        xy=np.repeat(self.xy[-1][-1:],n+1,axis=0)
        self.add(xy,heading+angles,np.zeros(n+1),np.diff(elapsed),np.zeros(n),"pivot")
        self.events.append(dict(x=float(xy[0,0]),y=float(xy[0,1]),turn_deg=float(np.rad2deg(delta)),
                                duration_s=float(elapsed[-1])))

    def sled_at_gate(self,target,rate):
        b=self.b[-1][-1]
        if abs(b-target)<1e-10: return
        beta=np.linspace(b,target,max(2,1+int(np.ceil(abs(np.rad2deg(b-target))))))
        dt=np.abs(np.diff(beta))/rate
        self.add(np.repeat(self.xy[-1][-1:],len(beta),axis=0),np.full(len(beta),self.h[-1][-1]),
                 beta,dt,dt,"gate_sled")


def prepare(name,root,args,global_route,*,surface=None,route_builder=compose):
    # The historical clearance module imports its adjacent speed-study run.py.
    sys.path.insert(0,str(DOCS/"scripts/speed_study"))
    from clearance import bounds
    from speed_study.run import Surface
    m=root/name/"mission"
    if (m/"preparation.json").exists(): raise FileExistsError(m)
    (m/"route").mkdir(parents=True,exist_ok=True)
    base=surface or DOCS/"results/case1_simplified_t1_global"
    pieces,area,source=route_builder(name,global_route)
    cfg=global_route["configuration"]
    mission_path=DOCS/"missions/case1_t1_rov_lass_exterior.json"
    mission=read(mission_path)
    profile_path=(mission_path.parent/mission["equipment_profile"]["path"]).resolve()
    geometry_path=(mission_path.parent/mission["study_geometry"]["path"]).resolve()
    profile,geometry=read(profile_path),read(geometry_path)
    vehicle_path=args.planner/"config/shared/equipment/vehicles/rov_lass.json"
    vehicle=read(vehicle_path)
    if not vehicle["allow_turn_in_place"]["value"]: raise ValueError("Profile disallows pivots")
    hull_path=(vehicle_path.parent/vehicle["hull_geometry_file"]["value"]).resolve()
    hull=read(hull_path)
    axes={a["axis"]:a for a in vehicle["axes"]}
    def limit(axis,key): return min(abs(v) for v in axes[axis][key]["value"])
    yaw_rate=np.deg2rad(limit("yaw","velocity_limits")); yaw_accel=np.deg2rad(limit("yaw","acceleration_limits"))
    accel=min(limit(a,"acceleration_limits") for a in ("surge","sway","heave"))
    speed=mission["survey"]["nominal_speed_mps"]
    joint=vehicle["mounting"]["joint"]
    tilt=profile["mounting"]["nominal_pose_model"]["payload_tilt"]
    tilt["limits_deg"]=joint["angle_limits_deg"]["value"]
    tilt["maximum_tilt_rate_deg_s"]=joint["max_rate_deg_s"]["value"]
    gate_path=base/("gate_on_original_surface.json" if surface else "gate_on_simplified_surface.json")
    gate_beta=np.deg2rad(read(gate_path)["initial_lass_tilt_deg"])
    mission["route"]["entry_payload_tilt_deg"]=0.  # Each moving leg starts and finishes with neutral sled.
    grid_path=base/"screen_grid.tif"; grid=Surface(grid_path)
    terrain=LocalTerrain(grid.z,grid.affine,grid.target.astype(bool),area)
    rays=RayTerrain(terrain)
    settings_path=DOCS/"missions/case1_t1_multibeam_screen.json"
    settings=dict(read(settings_path),station_step_m=.125)
    gate=np.array([cfg["gate_east_m"],cfg["gate_north_m"]])
    gate_h=np.deg2rad(90-cfg["gate_heading_clockwise_from_north_deg"])
    plan=Schedule(gate,gate_h,gate_beta)
    sled_rate=np.deg2rad(tilt["maximum_tilt_rate_deg_s"])*settings["schedule_slew_fraction"]
    plan.sled_at_gate(0.,sled_rate)
    missed=0
    off=mission["survey"]["nominal_offset_m"]
    def elevation(xy,h,b):
        x,y=xy.T
        z=grid.elevation(x+off*np.sin(b)*np.cos(h),y+off*np.sin(b)*np.sin(h))+off*np.cos(b)
        return np.where(np.isfinite(grid.elevation(x,y)),z,np.nan)
    bridge_checks=[]
    subcells=Subcells(grid,2)
    for idx,group in motion_groups(pieces):
        piece=group[0]
        face=None
        if piece.kind=="orbit":
            center=piece.curve.center
            def face(s,xy,h,k): return np.unwrap(np.arctan2(center[1]-xy[:,1],center[0]-xy[:,0]))
        cuts=np.cumsum([p.curve.length for p in group])[:-1]
        st=reference_stations(group,terrain,rays,mission,profile,geometry,settings,face,interior_stations=cuts)
        xy,h,b=st["points"][:,:2],st["h"],st["b"]
        missed+=int(np.sum(st["construction_supported"] & ~st["eligible"]))
        plan.pivot(h[0],yaw_rate,yaw_accel)
        z=elevation(xy,h,b)
        ds=np.linalg.norm(np.diff(xy,axis=0),axis=1)
        dz=np.diff(z); dist=np.where(np.isfinite(dz),np.hypot(ds,dz),ds)
        q=np.r_[0,np.cumsum(dist)]
        member=np.searchsorted(cuts,(st["s"][:-1]+st["s"][1:])/2)
        kinds=np.array([p.kind for p in group])[member]
        plan.add(xy,h,b,np.diff(rest_clock(q,speed,accel)),dist/speed,kinds,
                 np.where(np.isin(kinds,["survey","orbit"]),idx+member,-1))
        for k in range(1,len(group),2):
            interval=np.flatnonzero(member==k);nodes=np.r_[interval,interval[-1]+1]
            # Bound the swept box between neighboring stations for straight,
            # constant-yaw, linearly interpolated motion. Use lower endpoint Z.
            swept=copy.deepcopy(hull)
            swept["size_xyz_m"]["value"][0]+=float(ds[interval].max())
            mid=np.column_stack(((xy[interval]+xy[interval+1])/2,np.minimum(z[interval],z[interval+1])))
            slack=subcells.clearance(mid,h[interval],vehicle,swept,True)
            finite=np.isfinite(slack);known=bool(finite.all() and st["eligible"][nodes].all())
            bridge_checks.append(dict(piece=idx+k,start=xy[interval[0]].tolist(),end=xy[nodes[-1]].tolist(),
                       length_m=float(ds[interval].sum()),supported=known,
                       min_known_slack_m=float(slack[finite].min()) if finite.any() else None,
                       passed=bool(known and np.all(slack>0))))
    plan.pivot(gate_h,yaw_rate,yaw_accel)
    plan.sled_at_gate(gate_beta,sled_rate)
    xy=np.concatenate(plan.xy); h=np.unwrap(np.concatenate(plan.h)); b=np.concatenate(plan.b)
    dt=np.concatenate(plan.dt); ideal=np.concatenate(plan.ideal); leg=np.concatenate(plan.leg)
    kind=np.concatenate(plan.kind); t=np.r_[0,np.cumsum(dt)]
    ds=np.linalg.norm(np.diff(xy,axis=0),axis=1); s=np.r_[0,np.cumsum(ds)]
    z=elevation(xy,h,b); supported=np.isfinite(z[:-1]) & np.isfinite(z[1:])
    if not np.allclose(xy[[0,-1]],gate,atol=1e-7,rtol=0): raise ValueError("Open gate")
    if not np.all(ds[kind=="pivot"]==0): raise ValueError("Pivot translates")
    if not np.all(leg[np.isin(kind,["pivot","transfer","through","return","gate_sled"])]==-1):
        raise ValueError("Camera enabled outside imaging passes")
    support=support_polygon(grid.rect.astype(bool),grid.affine,area)
    _,_,required,physical=bounds(grid,xy,h,support,vehicle,hull)
    robust=subcells.clearance(np.column_stack((xy,z)),h,vehicle,hull,True)
    witness=z<required
    if np.any(witness & (robust>0)): raise ValueError("Contradictory hull screens")
    states=np.select([witness,~np.isfinite(robust),robust>0],[1,2,3],default=4)
    # Distance alone cannot measure the risk of a stationary vehicle rotating.
    weights=np.r_[ds,0]/2+np.r_[0,ds]/2
    pivot=kind=="pivot"
    frac=lambda indicator:(indicator[:-1].astype(float)+indicator[1:].astype(float))/2
    info=dict(route=name,clock="stop-turn-go",station_step_m=.125,pivot_sample_max_deg=2,
              translation_accel_mps2=accel,yaw_speed_deg_s=np.rad2deg(yaw_rate),yaw_accel_deg_s2=np.rad2deg(yaw_accel),
              sled_limits_deg=tilt["limits_deg"],survey_m=float(ds[leg>=0].sum()),connection_m=float(ds[leg<0].sum()),
              pivot_count=len(plan.events),pivot_s=dt[pivot].sum(),ideal_s=ideal.sum(),total_s=t[-1],
              gate_setup_s=dt[kind=="gate_sled"].sum(),translational_ramp_cost_s=(dt-ideal)[ds>0].sum(),
              unknown_height_motion_s=dt[(ds>0)&~supported].sum(),standoff_m=off,supported_first_hit_fail=missed,
              margin_witness_m=weights@witness,bare_contact_witness_m=weights@(z<physical),unknown_m=weights@(states==2),
              pivot_margin_witness_s=dt[pivot]@frac(witness)[pivot],pivot_unknown_s=dt[pivot]@frac(states==2)[pivot],
              pivot_inconclusive_s=dt[pivot]@frac(states==4)[pivot],max_yaw_rate_deg_s=np.max(abs(np.rad2deg(np.diff(h))/dt)),
              max_sled_rate_deg_s=np.max(abs(np.rad2deg(np.diff(b))/dt)))
    if bridge_checks: info["crossings"]=bridge_checks
    route=m/"route/global_route.json"
    save_json(route,dict(configuration=cfg,turn_mode="adjacent_pivot",stationary_yaws=plan.events,
                        note="Yaw events are interleaved with the following moving pieces in the timed stations.",
                        pieces=[dict(kind=p.kind,region=p.region,block=p.block,curve=p.curve.parameters()) for p in pieces]))
    pd.DataFrame(dict(s_m=s,east_m=xy[:,0],north_m=xy[:,1],heading_rad=h,pitch_rad=b,
                      kind=np.concatenate((kind,kind[-1:])))).to_csv(m/"stations.csv",index=False)
    np.savez_compressed(m/"clock.npz",xy=xy,s=s,t=t,pitch=b,supported=supported,acquisition_leg=leg,
                        ideal_t=np.r_[0,np.cumsum(ideal)],interval_kind=kind)
    np.savez_compressed(m/"clearance.npz",state=states)
    inputs=[route,m/"clock.npz",m/"clearance.npz",m/"stations.csv",mission_path,grid_path,gate_path,
            settings_path,source,geometry_path,profile_path,vehicle_path,hull_path,root/"native/global_route.json",
            Path(__file__).resolve(),Path(__file__).with_name("pivot_routes.py").resolve()]
    save_json(m/"preparation.json",dict(info,sources={str(p.resolve()):digest(p) for p in inputs}))
    print(f"{name}: {info['connection_m']:.1f} m links; {len(plan.events)} pivots; {t[-1]/3600:.2f} h",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--planner",type=Path,default=Path.home()/"cpp_projects/seafloor_planner")
    p.add_argument("--research",type=Path,default=Path.home()/"python_projects/offline_cpp")
    p.add_argument("--cases",nargs="+",choices=CASES+CONTROLS,default=CASES+CONTROLS)
    args=p.parse_args(); sys.path.insert(0,str(args.research))
    root=args.out.resolve(); root.mkdir(parents=True,exist_ok=True)
    global_route=read(root/"native/global_route.json") if (root/"native/global_route.json").exists() else native(args.planner,root)
    for case in args.cases: prepare(case,root,args,global_route)
