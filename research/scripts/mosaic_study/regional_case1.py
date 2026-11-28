"""Construct the paired Case 1 boulder interventions. No route is declared safe here."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import rasterio
from rasterio.features import shapes
from rasterio.warp import transform_geom
from shapely.geometry import LineString, Polygon, shape
from shapely.ops import unary_union

from prepare_spacing import DOCS, prepare, read
from case1_route_geometry import (ConnectorFactory, Piece, check_route, curve_tangent, lines_in_polygon,
                                  order_blocks, save_json)
from case1_route_report import read_pieces

REFERENCE = DOCS / "results/case1_t2_headings/bearing_090/mission/route/global_route.json"


class Ellipse:
    """Counterclockwise, one complete orbit; heading() is the motion tangent, not yaw."""
    def __init__(self, center, radii, angle, phase=0.):
        self.center, self.radii = np.asarray(center), np.asarray(radii)
        self.angle, self.phase = angle, phase
        c, s = np.cos(angle), np.sin(angle)
        self.axes = np.array([[c, s], [-s, c]])
        self.start = self.end = self.points([0.])[0]
        self.max_abs_curvature = self.radii[0] / self.radii[1]**2
        self.length = LineString(self.points(np.linspace(0, 1, 4097))).length

    def points(self, u):
        t = self.phase + 2*np.pi*np.asarray(u)
        return self.center + (np.column_stack((np.cos(t),np.sin(t)))*self.radii) @ self.axes

    def heading(self, u):
        t = self.phase + 2*np.pi*np.asarray(u)
        x, y = self.radii
        return self.angle + np.arctan2(y*np.cos(t), -x*np.sin(t))

    def sample(self, step):
        # Bound chord length by bounding speed in the angle parameter.
        return self.points(np.linspace(0, 1, max(5,int(np.ceil(2*np.pi*max(self.radii)/step))+1)))

    def parameters(self):
        return dict(type="ellipse",center=self.center.tolist(),radii=self.radii.tolist(),
                    angle=self.angle,phase=self.phase)


def decode(route):
    pieces=[]
    for item in route["pieces"]:
        val=item["curve"]
        if val["type"]=="ellipse":
            ellipse=Ellipse(val["center"],val["radii"],val["angle"],val["phase"])
            pieces.append(Piece("orbit",item["region"],item["block"],ellipse))
        else:
            pieces.extend(read_pieces(dict(pieces=[item])))
    return pieces


def inward_yaw(center, blend_m):
    def yaw(s, xy, motion, kind):
        idx=np.flatnonzero(kind=="orbit")
        if not len(idx):
            return motion
        if not np.all(np.diff(idx)==1):
            raise ValueError("Expected exactly one orbit")
        # Only blend while the camera is off. Never reorient adjacent survey images.
        distance=np.maximum.reduce([s[idx[0]]-s,s-s[idx[-1]],np.zeros_like(s)])
        survey=np.flatnonzero(kind=="survey")
        before=survey[survey<idx[0]]
        after=survey[survey>idx[-1]]
        span=np.where(s<s[idx[0]],min(blend_m,s[idx[0]]-s[before[-1]]) if len(before) else blend_m,
                      min(blend_m,s[after[0]]-s[idx[-1]]) if len(after) else blend_m)
        u=np.clip(1-distance/span,0,1)
        toward=np.arctan2(center[1]-xy[:,1],center[0]-xy[:,0])
        # Unwrap relative yaw outwards from the orbit, where the branch is well-defined.
        delta=np.angle(np.exp(1j*(toward-motion)))
        delta[:idx[0]+1]=np.unwrap(delta[:idx[0]+1][::-1])[::-1]
        delta[idx[-1]:]=np.unwrap(delta[idx[-1]:])
        return np.unwrap(motion + u*u*(3-2*u)*delta)
    return yaw


def mask_polygon(mask,transform):
    return unary_union([shape(g) for g,_ in shapes(mask.astype("uint8"),mask=mask,transform=transform)])


def components(geom):
    if geom.geom_type=="LineString":
        if geom.length>1e-5:
            coords=np.asarray(geom.coords)
            yield coords[[0,-1]]
    elif hasattr(geom,"geoms"):
        for child in geom.geoms:
            yield from components(child)


def study(args,regions=None,inventory_path=None):
    from src.route_curves import CurvePart
    from src.continuous_coverage_route import partition_sweep_blocks
    from src.coverage_proxy_comparison import TrackSegment
    reg=regions or DOCS/"results/case1_simplified_t1_global/regions"
    candidates=pd.read_csv(reg/"knoll_candidates.csv").query("status=='selected'")
    if len(candidates)!=1:
        raise ValueError("Case 1 paired study expects one selected feature")
    seed=candidates.iloc[0]
    cells=pd.read_csv(reg/"knoll_cells.csv")
    core=cells[(cells.id==seed.id)&(cells.layer=="core")]
    with rasterio.open(reg/"planning_labels.tif") as ds:
        labels,aff=ds.read(1),ds.transform
        region=mask_polygon(labels==seed.owner,aff)
        x,y=aff*(core.col.values+.5,core.row.values+.5)
    xy=np.column_stack((x,y))
    eigen,axes=np.linalg.eigh(np.cov(xy.T))
    # For a filled uniform ellipse its semiaxes are twice the coordinate SDs.
    major=axes[:,1]
    theta=np.arctan2(major[1],major[0])%np.pi
    ellipse=Ellipse(xy.mean(axis=0),2*np.sqrt(eigen[::-1]),theta)
    disk=Polygon(ellipse.sample(.03))
    if args.variant=="D" and not region.covers(disk):
        raise ValueError("Orbit would leave the selected region")
    with rasterio.open(reg.parent/"screen_grid.tif") as ds:
        terrain=ds.read(1)
    cap=mask_polygon((labels==seed.owner)&(terrain>=seed.base_m+.75*seed.height_m),aff).intersection(disk)
    if cap.is_empty:
        raise ValueError("No represented summit cap")

    def build(planner,base,out,spacing,_):
        ref=read(REFERENCE)
        cfg=ref["configuration"]
        polygon=Path(cfg["target_polygon"])
        area=shape(transform_geom(cfg["polygon_crs"],cfg["metric_crs"],read(polygon)["features"][0]["geometry"]))
        owner=region.intersection(area)
        gate=np.array([cfg["gate_east_m"],cfg["gate_north_m"]])
        h=np.deg2rad(90-cfg["gate_heading_clockwise_from_north_deg"])
        tangent=np.array([np.cos(h),np.sin(h)])
        radius=cfg["min_turn_radius_m"]
        transit=area.buffer(cfg["maneuver_buffer_m"],quad_segs=32)
        factory=ConnectorFactory(transit,radius,cfg)
        original=[p for p in decode(ref) if p.kind=="survey"]
        # Clip the actual 90-degree lanes, rather than restarting their phase in each mask.
        outer=[]; local=[]
        for p in original:
            line=LineString([p.curve.start,p.curve.end])
            outer.extend(components(line.difference(owner)))
            local.extend(components(line.intersection(owner)))
        original_length=sum(p.curve.length for p in original)
        if abs(sum(np.linalg.norm(v[1]-v[0]) for v in outer+local)-original_length)>1e-4:
            raise ValueError("Split lost or duplicated baseline survey length")
        outside=area.difference(owner)
        # Keep the same visited background runs AND direction for all regional proposals.
        def blocks(lines,region_id,axis):
            paths=[TrackSegment(region_id,region_id,axis,spacing,tuple(map(tuple,v))) for v in lines]
            grouped={}
            for p in partition_sweep_blocks(paths)[0]:
                grouped.setdefault(p.pattern_id,[]).append(np.asarray(p.points))
            return [(region_id,key,rows) for key,rows in grouped.items()]
        def orient(groups,start):
            ordered=[]
            for i,rev in order_blocks(groups,start):
                rid,bid,lines=groups[i]
                for v in ([v[::-1] for v in lines[::-1]] if rev else lines):
                    ordered.append(Piece("survey",rid,bid,CurvePart(*v)))
            return ordered
        background=orient(blocks(outer,0,0.),gate)
        # Insert the local block at the same place for every alternative.
        split=min(range(1,len(background)),key=lambda i:
                  np.linalg.norm(background[i-1].curve.end-ellipse.center)+
                  np.linalg.norm(background[i].curve.start-ellipse.center))
        start=background[split-1].curve.end
        axis=0. if args.variant=="B" else (90-args.local_bearing)%180
        if args.variant!="B":
            local=lines_in_polygon(owner,axis,spacing,cfg["phase_fraction"])
        if args.variant=="D":
            keep=owner.difference(disk).union(cap)
            local=[v for line in local for v in components(LineString(line).intersection(keep))]
        target=orient(blocks(local,int(seed.owner),axis),start)
        if args.variant=="D":
            # Choose only orbit entry phase/insertion by connector chord cost, not image scores.
            waypoints=[start]+[p.curve.end for p in target]
            nextpoints=[p.curve.start for p in target]+[background[split].curve.start]
            trial=ellipse.points(np.arange(16)/16)
            i,j=min(((i,j) for i in range(len(waypoints)) for j in range(len(trial))),
                    key=lambda ij: np.linalg.norm(waypoints[ij[0]]-trial[ij[1]])+
                    np.linalg.norm(trial[ij[1]]-nextpoints[ij[0]])-
                    np.linalg.norm(waypoints[ij[0]]-nextpoints[ij[0]]))
            arc=Ellipse(ellipse.center,ellipse.radii,theta,2*np.pi*j/16)
            target.insert(i,Piece("orbit",int(seed.owner),-2,arc))
        visits=background[:split]+target+background[split:]
        if inventory_path is not None:
            save_json(inventory_path,dict(local_owner=int(seed.owner),local_axis_ccw_east_deg=axis,
                pieces=[dict(kind=p.kind,region=p.region,block=p.block,curve=p.curve.parameters()) for p in visits]))
            return
        pieces=[]; pt,t=gate,tangent
        for p in visits:
            for c in factory.connect(pt,p.curve.start,t,curve_tangent(p.curve)):
                pieces.append(Piece("transfer",p.region,p.block,c))
            pieces.append(p)
            pt,t=p.curve.end,curve_tangent(p.curve,True)
        for c in factory.connect(pt,gate,t,tangent):
            pieces.append(Piece("return",0,-1,c))
        checks=check_route(pieces,area,{0:outside,int(seed.owner):owner},gate,tangent,radius,
                           cfg["check_step_m"],transit_area=transit)
        route=dict(configuration=cfg,planar_checks=checks,design=args.variant,local_axis_ccw_east_deg=axis,
                   local_owner=int(seed.owner),outer_strip_count=len(background),local_pass_count=len(target),
                   orbit_radii_m=ellipse.radii.tolist(),cap_height_fraction=.75,yaw_blend_max_m=4.,
                   complete_planar_length_m=sum(p.curve.length for p in pieces),
                   survey_strip_count=sum(p.kind=="survey" for p in visits),
                   length_by_kind_m={k:sum(p.curve.length for p in pieces if p.kind==k) for k in sorted({p.kind for p in pieces})},
                   pieces=[dict(kind=p.kind,region=p.region,block=p.block,curve=p.curve.parameters()) for p in pieces])
        (out/"route").mkdir()
        save_json(out/"route/global_route.json",route)
        return route,polygon,[REFERENCE,polygon,Path(__file__).resolve(),reg/"planning_labels.tif",
                              reg/"knoll_candidates.csv",reg/"knoll_cells.csv",Path(sys.modules["case1_route_geometry"].__file__)]
    if inventory_path is not None:
        build(args.planner,None,None,args.spacing,None)
    else:
        prepare(args, build, decode, inward_yaw(ellipse.center,4.) if args.variant=="D" else None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("variant",choices=["B","C","D"])
    p.add_argument("--out",type=Path,required=True,help="Fresh mission directory")
    p.add_argument("--local-bearing",type=float,default=0.,help="Clockwise from grid north; irrelevant for B")
    p.add_argument("--planner",type=Path,default=Path.home()/"cpp_projects/seafloor_planner")
    p.add_argument("--research",type=Path,default=Path.home()/"python_projects/offline_cpp")
    args=p.parse_args()
    args.spacing,args.bearing=2.,90.
    sys.path.insert(0,str(args.research))
    study(args)
