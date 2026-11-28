"""Compose Case 1 imaging passes with adjacent sweeps and zero-radius pivots."""
import itertools
import subprocess
from pathlib import Path

import numpy as np
from shapely.geometry import LineString
from rasterio.warp import transform_geom
from shapely.geometry import shape

from regional_case1 import DOCS, Ellipse, Piece, decode, read, save_json

PRIOR=DOCS/"results/case1_t2_regional"
BASE=DOCS/"results/case1_t2_headings/bearing_090/mission"
CASES=("A","B","C","C_contour","D","D_contour","O","T")
CONTROLS=("A_order","A_reverse")


def straight(p,q,kind="transfer",region=0,block=0):
    from src.route_curves import CurvePart
    return Piece(kind,region,block,CurvePart(np.array(p),np.array(q)))


def strokes(legs):
    """Inventory ignores traversal direction and order, not clipped endpoints."""
    return sorted(tuple(sorted((tuple(p.curve.start),tuple(p.curve.end)))) for p in legs if p.kind=="survey")


def distance(a,b):
    return float(np.linalg.norm(a-b))


def adjacent(group,entry):
    """Try both sweep directions and both initial ends, visiting adjacent offsets."""
    v=max(group,key=lambda p:p.curve.length).curve
    axis=v.end-v.start
    axis=axis/np.linalg.norm(axis)
    normal=np.array([-axis[1],axis[0]])
    rows=sorted(group,key=lambda p:(round(((p.curve.start+p.curve.end)/2)@normal,5),
                                     ((p.curve.start+p.curve.end)/2)@axis))
    trials=[]
    for order,forward in itertools.product((rows,rows[::-1]),(False,True)):
        trial=[]
        for j,p in enumerate(order):
            a,b=p.curve.start,p.curve.end
            if bool((b-a)@axis>0)!=(forward^(j%2==1)):
                a,b=b,a
            trial.append(straight(a,b,p.kind,p.region,p.block))
        trials.append(trial)
    return min(trials,key=lambda seq:distance(entry,seq[0].curve.start)+sum(
        distance(a.curve.end,b.curve.start) for a,b in zip(seq,seq[1:])))


def insertion(visits,extra,entry,exit):
    """Insert at a tested junction by added straight transfer length only."""
    if extra.kind=="orbit":
        arc=extra.curve
        choices=[Piece("orbit",extra.region,-2,Ellipse(arc.center,arc.radii,arc.angle,2*np.pi*j/16)) for j in range(16)]
    else:
        a,b=extra.curve.start,extra.curve.end
        choices=[extra,straight(b,a,extra.kind,extra.region,extra.block)]
    def cost(i,p):
        a=visits[i-1].curve.end if i else entry
        b=visits[i].curve.start if i<len(visits) else exit
        return distance(a,p.curve.start)+distance(p.curve.end,b)-distance(a,b)
    i,p=min(itertools.product(range(len(visits)+1),choices),key=lambda ip:cost(*ip))
    return visits[:i]+[p]+visits[i:]


def native(planner,out):
    settings=read(BASE/"route_settings.json")
    settings.update(turn_mode="adjacent_pivot",pivot_vehicle_profile=str(planner/"config/shared/equipment/vehicles/rov_lass.json"))
    config=out/"pivot_settings.json"
    save_json(config,settings)
    subprocess.run([planner/"build/routing/global_route","--config",config,"--output",out/"native"],check=True)
    return read(out/"native/global_route.json")


def compose(name,global_route,source=None,center=None):
    cfg=global_route["configuration"]
    gate=np.array([cfg["gate_east_m"],cfg["gate_north_m"]])
    polygon=Path(cfg["target_polygon"])
    area=shape(transform_geom(cfg["polygon_crs"],cfg["metric_crs"],read(polygon)["features"][0]["geometry"]))
    allowed=area.buffer(cfg["maneuver_buffer_m"],quad_segs=32)
    if source is None:
        source=(BASE if name=="A" or name in CONTROLS else PRIOR/name/"mission")/"route/global_route.json"
    archived=[p for p in decode(read(source)) if p.kind in ("survey","orbit")]
    uniform=decode({"pieces":[p for p in global_route["pieces"] if p["kind"]=="survey"]})
    if name=="A_order":
        visits=archived  # Change joins and timing, but not a single survey pose in plan view.
    elif name=="A_reverse":
        visits=[straight(p.curve.end,p.curve.start,p.kind,p.region,p.block) for p in reversed(uniform)]
    elif name in ("A","O","T","A_order_O"):
        visits=uniform if name!="A_order_O" else [p for p in archived if p.block!=-2]
        if name!="A":
            extra,=[p for p in archived if p.block==-2]
            visits=insertion(visits,extra,gate,gate)
    else:
        def grouped(items,start):
            result=[]
            for _,batch in itertools.groupby(items,key=lambda p:p.block):
                result+=adjacent(list(batch),result[-1].curve.end if result else start)
            return result
        background=grouped([p for p in archived if p.region==0],gate)
        inner=[p for p in archived if p.region!=0]
        # Fixed insertion point across variants, determined by the detected footprint.
        if center is None:
            seedfile=PRIOR/"D/mission/route/global_route.json"
            center=next(p.curve.center for p in decode(read(seedfile)) if p.kind=="orbit")
        i=min(range(1,len(background)),key=lambda k:distance(background[k-1].curve.end,center)+distance(background[k].curve.start,center))
        a,b=background[i-1].curve.end,background[i].curve.start
        local=grouped([p for p in inner if p.kind=="survey"],a)
        for p in inner:
            if p.kind=="orbit": local=insertion(local,p,a,b)
        visits=background[:i]+local+background[i:]
    if strokes(visits)!=strokes(archived):
        raise ValueError(f"{name}: imaging strip inventory changed")
    moving=[]; pt=gate
    for p in visits:
        if distance(pt,p.curve.start)>1e-8:
            moving.append(straight(pt,p.curve.start))
        moving.append(p); pt=p.curve.end
    if distance(pt,gate)>1e-8: moving.append(straight(pt,gate,"return"))
    for p in moving:
        trace=LineString(p.curve.sample(.125))
        if not allowed.buffer(1e-7).covers(trace):
            raise ValueError(f"{name}: direct connector leaves permitted maneuver area")
    if name=="A":
        length=sum(p.curve.length for p in moving)
        if abs(length-global_route["complete_planar_length_m"])>1e-5:
            raise ValueError("Reconstructed uniform path differs from native pivot route")
    return moving,area,source
