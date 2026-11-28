"""Keep the uniform strips; replace one connector by a local orbit or transverse tie strip."""
import argparse
from pathlib import Path
import sys

import numpy as np
from rasterio.warp import transform_geom
from shapely.geometry import shape

from regional_case1 import (REFERENCE, ConnectorFactory, Ellipse, Piece, check_route,
                           curve_tangent, decode, inward_yaw, prepare, read, save_json, mask_polygon, DOCS)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orbit-route",type=Path,required=True)
    p.add_argument("--tie-strip",action="store_true",help="Cross the owner north-south, extending two spacings at either end")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--planner",type=Path,default=Path.home()/"cpp_projects/seafloor_planner")
    p.add_argument("--research",type=Path,default=Path.home()/"python_projects/offline_cpp")
    args=p.parse_args()
    args.spacing,args.bearing=2.,90.
    sys.path.insert(0,str(args.research))
    source=next(p for p in decode(read(args.orbit_route)) if p.kind=="orbit")
    orbit=source.curve

    def build(planner,base,out,spacing,bearing):
        ref=read(REFERENCE)
        cfg=ref["configuration"]
        original=decode(ref)
        polygon=Path(cfg["target_polygon"])
        area=shape(transform_geom(cfg["polygon_crs"],cfg["metric_crs"],read(polygon)["features"][0]["geometry"]))
        gate=np.array([cfg["gate_east_m"],cfg["gate_north_m"]])
        h=np.deg2rad(90-cfg["gate_heading_clockwise_from_north_deg"])
        tangent=np.array([np.cos(h),np.sin(h)])
        radius=cfg["min_turn_radius_m"]
        transit=area.buffer(cfg["maneuver_buffer_m"],quad_segs=32)
        factory=ConnectorFactory(transit,radius,cfg)
        extra_files=[]
        if args.tie_strip:
            from src.route_curves import CurvePart
            import rasterio
            from shapely.geometry import LineString
            label_file=DOCS/"results/case1_simplified_t1_global/regions/planning_labels.tif"
            extra_files.append(label_file)
            with rasterio.open(label_file) as ds:
                owner=mask_polygon(ds.read(1)==source.region,ds.transform)
            x,y=orbit.center
            chord=LineString([[x,area.bounds[1]],[x,area.bounds[3]]]).intersection(owner)
            lo,hi=chord.bounds[1]-2*spacing,chord.bounds[3]+2*spacing
            ends=np.array([[x,lo],[x,hi]])
            if not area.covers(LineString(ends)):
                raise ValueError("Requested tie strip would leave the target AOI")
            passes=[CurvePart(*ends),CurvePart(*ends[::-1])]
        else:
            passes=[Ellipse(orbit.center,orbit.radii,orbit.angle,orbit.phase+2*np.pi*j/16) for j in range(16)]
        survey=[i for i,p in enumerate(original) if p.kind=="survey"]
        options=[]
        for a,b in zip(survey,survey[1:]):
            entry,exit=original[a].curve,original[b].curve
            removed=sum(p.curve.length for p in original[a+1:b])
            for j,maneuver in enumerate(passes):
                lower=np.linalg.norm(maneuver.start-entry.end)+np.linalg.norm(maneuver.end-exit.start)-removed
                options.append((lower,a,b,j,removed))
        best=np.inf
        for lower,a,b,j,removed in sorted(options):
            if lower>=best:
                break
            arc=passes[j]
            v,w=original[a].curve,original[b].curve
            try:
                first=factory.connect(v.end,arc.start,curve_tangent(v,True),curve_tangent(arc))
                second=factory.connect(arc.end,w.start,curve_tangent(arc,True),curve_tangent(w))
            except ValueError:
                continue
            cost=sum(c.length for c in first+second)-removed
            if cost<best:
                best=cost
                middle=([Piece("transfer",0,-1,c) for c in first]+
                        [Piece("survey" if args.tie_strip else "orbit",0 if args.tie_strip else source.region,-2,arc)]+
                        [Piece("transfer",0,-1,c) for c in second])
                chosen=original[:a+1]+middle+original[b:]
        if not np.isfinite(best):
            raise ValueError("No validated connector insertion found")
        checks=check_route(chosen,area,{0:area},gate,tangent,radius,cfg["check_step_m"],transit_area=transit)
        route=dict(ref,design="T" if args.tie_strip else "O",local_owner=source.region,planar_checks=checks,
                   survey_strip_count=sum(p.kind=="survey" for p in chosen),
                   sequence_method="unchanged uniform route; least added connector length at tested inter-strip joins/phases",
                   pieces=[dict(kind=p.kind,region=p.region,block=p.block,curve=p.curve.parameters()) for p in chosen],
                   complete_planar_length_m=sum(p.curve.length for p in chosen),
                   length_by_kind_m={k:sum(p.curve.length for p in chosen if p.kind==k) for k in {p.kind for p in chosen}})
        for key in ("configuration_sha256","routing_profile_sha256"):
            route.pop(key,None)
        (out/"route").mkdir()
        save_json(out/"route/global_route.json",route)
        return route,polygon,[Path(__file__).resolve(),REFERENCE,polygon,args.orbit_route.resolve(),
                              Path(sys.modules["regional_case1"].__file__),*extra_files]
    prepare(args,build,decode,None if args.tie_strip else inward_yaw(orbit.center,4.))


if __name__=="__main__":
    main()
