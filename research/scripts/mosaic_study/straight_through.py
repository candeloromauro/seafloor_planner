"""Test camera-off, uninterrupted transits through another survey region on original Case 1."""
import argparse
from functools import lru_cache
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from shapely.geometry import LineString, shape

from original_case1 import target
from pivot_routes import read, save_json, straight
from prepare_pivots import prepare
from whole_map_study import DOCS, OUT, PLANNER, RESEARCH, SURFACE, mission, native_global, score

DEST=DOCS/"results/case1_t2_straight_through"
BASE=mission(OUT,"regional_light")


def joins(strokes,zones,area):
    """Enumerate only neighboring fragments of the same owner on the same lane."""
    rows={}
    origin=np.asarray(area.centroid.coords[0])
    for i,p in enumerate(strokes,1):
        zone=zones[p["region"]]
        theta=np.deg2rad(zone["bearing"]); axis=np.array([np.sin(theta),np.cos(theta)])
        a,b=np.asarray([p["curve"]["start"],p["curve"]["end"]])-origin
        q,r=a@axis,b@axis;offset=(a+b)@np.array([-axis[1],axis[0]])/2
        rows.setdefault((p["region"],round(offset,5)),[]).append((min(q,r),i if r>q else -i))
    edges=set()
    for (rid,_),row in rows.items():
        ids=[v for _,v in sorted(row)]
        for a,b in zip(ids,ids[1:]):
            ab=ends(strokes,a)[1],ends(strokes,b)[0]
            gap=LineString(ab)
            if gap.length<1e-6 or not area.covers(gap):continue
            if gap.intersection(zones[rid]["polygon"]).length>1e-6:continue
            edges.update([(a,b),(-b,-a)])
    return edges


def ends(strokes,i):
    c=strokes[abs(i)-1]["curve"];points=np.array([c["start"],c["end"]])
    return points if i>0 else points[::-1]


def chain_reverse(c):return tuple(-i for i in reversed(c))


def search(strokes,edges,gate,gate_yaw,baseline,forbidden,speed):
    """Try each splice in both orientations at either former position; compare closed tours."""
    yaw_rate,yaw_acc=np.radians([baseline["yaw_speed_deg_s"],baseline["yaw_accel_deg_s2"]])
    def duration(length,rate,accel):
        return 2*np.sqrt(length/accel) if length<rate*rate/accel else length/rate+rate/accel
    def move(d):return duration(d,speed,baseline["translation_accel_mps2"])
    def yaw(a,b):return duration(abs(np.arctan2(np.sin(a-b),np.cos(a-b))),yaw_rate,yaw_acc)
    points={s:ends(strokes,s) for i in range(1,len(strokes)+1) for s in (i,-i)}
    points[0]=np.array([gate,gate])
    heading={i:np.arctan2(*(v[1]-v[0])[::-1]) for i,v in points.items()};heading[0]=gate_yaw
    @lru_cache(None)
    def link(i,j):
        delta=points[j][0]-points[i][1];d=np.linalg.norm(delta)
        if d<1e-8:return yaw(heading[i],heading[j])
        h=np.arctan2(delta[1],delta[0])
        return yaw(heading[i],h)+move(d)+yaw(h,heading[j])
    @lru_cache(None)
    def flight(c):return move(np.linalg.norm(points[c[-1]][1]-points[c[0]][0]))
    def cost(tour):
        return sum(flight(c) for c in tour)+sum(link(i,j) for i,j in zip(
            [0]+[c[-1] for c in tour],[c[0] for c in tour]+[0]))
    def orientations(c):return (c,chain_reverse(c))
    tour=[(i,) for i in range(1,len(strokes)+1)];total=cost(tour)
    while True:
        best=None;lowest=total
        starts={q[0]:(k,q) for k,c in enumerate(tour) for q in orientations(c)}
        for a,b in sorted(edges-forbidden):
            if -a not in starts or b not in starts:continue
            i,rev=starts[-a];j,right=starts[b]
            if i==j:continue
            merged=chain_reverse(rev)+right
            if any(e in forbidden for e in zip(merged,merged[1:])):continue
            for slot in [i,j]:
                alt=[merged if k==slot else c for k,c in enumerate(tour) if k==slot or k not in (i,j)]
                t=cost(alt)
                if t<lowest-1e-6:best,lowest=alt,t
        if best is None:return tour,total
        tour,total=best,lowest


def build(tour,strokes,gate,allowed,zones):
    pieces=[];bridge_ids={};last=gate
    for chain in tour:
        for k,i in enumerate(chain):
            a,b=ends(strokes,i);p=strokes[abs(i)-1]
            if np.linalg.norm(last-a)>1e-8:
                if k:bridge_ids[len(pieces)]=(chain[k-1],i)
                pieces.append(straight(last,a,"through" if k else "transfer"))
            if not zones[p["region"]]["polygon"].buffer(1e-7).covers(LineString([a,b])):
                raise ValueError("Survey pass no longer owned by its region")
            pieces.append(straight(a,b,"survey",p["region"],p["block"]));last=b
    if np.linalg.norm(last-gate)>1e-8:pieces.append(straight(last,gate,"return"))
    if sorted(abs(i) for c in tour for i in c)!=list(range(1,len(strokes)+1)):
        raise ValueError("Changed survey inventory")
    if not all(allowed.covers(LineString([p.curve.start,p.curve.end])) for p in pieces):
        raise ValueError("Complete route leaves permitted maneuver area")
    return pieces,bridge_ids


def experiment(root,reserve):
    if not np.isfinite(reserve) or reserve<0:raise ValueError("Nonnegative finite crossing reserve required")
    root.mkdir(parents=True,exist_ok=True)
    if (root/"decision.json").exists():raise FileExistsError("Use a fresh experiment directory")
    previous=read(BASE/"route/global_route.json");base=read(BASE/"preparation.json")
    c=previous["configuration"];area=target(previous);gate=np.array([c["gate_east_m"],c["gate_north_m"]])
    yaw=np.radians(90-c["gate_heading_clockwise_from_north_deg"])
    zones={k["zone"]:dict(bearing=k["bearing"],polygon=shape(k["geometry"])) for k in read(OUT/"regional_light/zones.json")["zones"]}
    strokes=[p for p in previous["pieces"] if p["kind"]=="survey"]
    edges=joins(strokes,zones,area);forbidden=set();trials=[]
    speed=read(DOCS/"missions/case1_t1_rov_lass_exterior.json")["survey"]["nominal_speed_mps"]
    selected=None
    while True:
        tour,seconds=search(strokes,edges,gate,yaw,base,forbidden,speed)
        pieces,ids=build(tour,strokes,gate,area.buffer(c["maneuver_buffer_m"],quad_segs=32).buffer(1e-7),zones)
        if not ids: break
        name=f"trial_{len(trials)+1:02d}";folder=root/name;folder.mkdir()
        g=native_global(folder,90)
        plan=folder/"design.json";save_json(plan,dict(ordered_chains=tour,crossing_ids=ids,
              baseline=str(BASE),estimated_planar_seconds=seconds,forbidden=sorted(forbidden)))
        prepare("route",folder,SimpleNamespace(planner=PLANNER),g,surface=SURFACE,route_builder=lambda *_:(pieces,area,plan))
        out=read(mission(root,name)/"preparation.json");checks=out["crossings"]
        bad={ids[r["piece"]] for r in checks if not r["passed"] or r["min_known_slack_m"]<=reserve}
        trials.append(dict(name=name,crossings=len(ids),failed=len(bad),hours=out["total_s"]/3600))
        print(trials[-1],flush=True)
        if not bad:
            if out["total_s"]<base["total_s"]: selected=name
            break
        if bad<=forbidden: raise ValueError("Rejected crossing reappeared")
        forbidden.update(bad)
    save_json(root/"decision.json",dict(potential_gaps=len(edges)//2,crossing_reserve_m=reserve,rejected_directions=sorted(forbidden),
              trials=trials,selected=selected or "unchanged_regional_light",
              condition="All used crossings bounded; complete modeled time below regional_light"))
    if selected:
        for phase in (0,.25,.5,.75):
            score(root,selected,phase);print("Scored",phase,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--out",type=Path,default=DEST)
    parser.add_argument("--crossing-reserve",type=float,default=0.,help="Additional sensitivity margin in metres; not a vehicle rating")
    args=parser.parse_args();sys.path.insert(0,str(RESEARCH));experiment(args.out.resolve(),args.crossing_reserve)
