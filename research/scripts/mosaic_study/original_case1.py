"""Transfer the Case 1 pivot study to the measured map. Keep a frozen-XY control."""
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
from shapely.geometry import shape
from rasterio.warp import transform_geom

from pivot_routes import BASE, CASES, CONTROLS, DOCS, PRIOR, decode, native, read, save_json
from prepare_pivots import prepare
from prepare_spacing import prepare as prepare_moving
from regional_case1 import inward_yaw
from score_pivots import phases

HERE=Path(__file__).resolve().parent
PIVOTS=DOCS/"results/case1_t2_pivots"
SIMPLE=DOCS/"results/case1_simplified_t1_global"


def target(global_route):
    cfg=global_route["configuration"]
    poly=read(Path(cfg["target_polygon"]))["features"][0]["geometry"]
    return shape(transform_geom(cfg["polygon_crs"],cfg["metric_crs"],poly))


def frozen(name,global_route):
    path=PIVOTS/name/"mission/route/global_route.json"
    return decode(read(path)),target(global_route),path


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--planner",type=Path,default=Path.home()/"cpp_projects/seafloor_planner")
    p.add_argument("--research",type=Path,default=Path.home()/"python_projects/offline_cpp")
    p.add_argument("--arm",choices=["transfer","refit","moving"],default="transfer")
    p.add_argument("--cases",nargs="+")
    args=p.parse_args();sys.path.insert(0,str(args.research))
    root=args.out.resolve(); surface=root/"surface"; arm=root/args.arm; arm.mkdir(exist_ok=True)
    if args.arm=="refit":
        from original_refit import inventory_builder
        builder=inventory_builder(surface,arm,args)
        names=args.cases or ["B","C","C_contour","O","T","A_order_O"]
    elif args.arm=="moving":
        names=args.cases or ["A","O"]
    else:
        builder=frozen;names=args.cases or CASES+CONTROLS
    if args.arm!="moving":
        g=read(arm/"native/global_route.json") if (arm/"native/global_route.json").exists() else native(args.planner,arm)
    for name in names:
        mission=arm/name/"mission"
        if args.arm=="moving" and not (mission/"preparation.json").exists():
            path=(BASE if name=="A" else PRIOR/name/"mission")/"route/global_route.json"
            route=read(path)
            def moving_route(planner,base,out,spacing,bearing):
                (out/"route").mkdir();save_json(out/"route/global_route.json",route)
                return route,Path(route["configuration"]["target_polygon"]),[path]
            orbit=next((p.curve for p in decode(route) if p.kind=="orbit"),None)
            args.out,args.spacing,args.bearing=mission,2.,90.
            prepare_moving(args,moving_route,decode,inward_yaw(orbit.center,4.) if orbit else None,
                           surface=surface,active_joint=True)
        elif not (mission/"preparation.json").exists():
            prepare(name,arm,args,g,surface=surface,route_builder=builder)
        if args.arm=="transfer":
            with np.load(mission/"clock.npz") as new,np.load(PIVOTS/name/"mission/clock.npz") as old:
                # Initial/final tilt is fitted to the actual map. Gate settlement
                # can therefore contain a different number of zero-distance nodes.
                n=new["interval_kind"]!="gate_sled"; o=old["interval_kind"]!="gate_sled"
                for k in ("acquisition_leg","interval_kind"):
                    np.testing.assert_array_equal(new[k][n],old[k][o])
                for end in (slice(None,-1),slice(1,None)):
                    np.testing.assert_allclose(new["xy"][end][n],old["xy"][end][o],rtol=0,atol=1e-8)
        for phase in phases(name if name!="A_order_O" else "O"):
            dest=arm/name/"timed"/f"phase_{int(100*phase):02d}";dest.mkdir(parents=True,exist_ok=True)
            cmd=[sys.executable,"-Bu",str(HERE/"run.py"),"--route-study",str(mission),"--out",str(dest),
                 "--terrain-study",str(surface),"--case1-core","--comparison-regions",str(SIMPLE/"regions"),
                 "--spatial-cross-pass","--overlap-sensitivity",".55",".65","--phase",str(phase)]
            with (dest/"score.log").open("w") as log: subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        print("Completed",args.arm,name,flush=True)


if __name__=="__main__":main()
