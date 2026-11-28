"""Paired Case 1 experiment: choose one uniform heading, then allow regional headings."""
import argparse
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

from original_case1 import target
from pivot_routes import DOCS, decode, read, save_json
from prepare_pivots import prepare

HERE=Path(__file__).resolve().parent
PREVIOUS=DOCS/"results/case1_t2_original"
SURFACE=PREVIOUS/"surface"
PROFILE=DOCS/"missions/case1_t2_whole_map.json"
PLANNER=Path.home()/"cpp_projects/seafloor_planner"
RESEARCH=Path.home()/"python_projects/offline_cpp"
OUT=DOCS/"results/case1_t2_whole_map"


def mission(root,name):
    alias=root/name/"alias.json"
    if alias.exists(): return mission(root,read(alias)["same_as"])
    if name in ("global_090","global_090_prior"):
        return PREVIOUS/"transfer"/("A" if name=="global_090" else "A_order")/"mission"
    return root/name/"route/mission"


def native_global(folder,bearing):
    file=folder/"native/global_route.json"
    if not file.exists():
        cfg=read(PREVIOUS/"transfer/pivot_settings.json")
        cfg.update(survey_heading_ccw_from_east_deg=(90-bearing)%180)
        settings=folder/"settings.json";save_json(settings,cfg)
        subprocess.run([PLANNER/"build/routing/global_route","--config",settings,"--output",file.parent],check=True)
    return read(file)


def score(root,name,phase):
    folder=root/name/f"phase_{int(phase*100):02d}"
    folder.mkdir(exist_ok=True,parents=True)
    if (folder/"score.json").exists(): return
    cmd=[sys.executable,"-Bu",HERE/"run.py","--out",folder,"--route-study",mission(root,name),
         "--terrain-study",SURFACE,"--planning-labels",SURFACE/"regions/planning_labels.tif",
         "--spatial-cross-pass","--case1-core","--phase",str(phase)]
    with (folder/"score.log").open("w") as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)


def calibrate(root,cfg):
    for bearing in cfg["bearings_deg"]:
        name=f"global_{bearing:03d}"
        folder=root/name;folder.mkdir(exist_ok=True)
        if not (mission(root,name)/"preparation.json").exists():
            g=native_global(folder,bearing)
            def route_builder(_,g):
                moving=[p for p in g["pieces"] if p["curve"]["type"]!="stationary_yaw"]
                return decode(dict(pieces=moving)),target(g),folder/"native/global_route.json"
            prepare("route",folder,SimpleNamespace(planner=PLANNER),g,surface=SURFACE,route_builder=route_builder)
        score(root,name,cfg["design_phase"])
        print("Scored",name,flush=True)
    score(root,"global_090_prior",cfg["design_phase"])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=("calibrate","design","validate","report"))
    p.add_argument("--out",type=Path,default=OUT)
    args=p.parse_args();root=args.out.resolve();root.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(RESEARCH))
    cfg=read(PROFILE)
    if args.stage=="calibrate":
        calibrate(root,cfg)
    elif args.stage=="design":
        from whole_map_design import design, split_control
        for name,width in {"regional":cfg["seam_width_in_spacings"],**cfg["design_sensitivity"]}.items():
            design(root,cfg,name,width)
        split_control(root)
    elif args.stage=="validate":
        selection=read(root/"selection.json")
        for phase in [cfg["design_phase"],*cfg["holdout_phases"]]:
            for name in [selection["uniform"],"regional",*cfg["design_sensitivity"],"split_control"]:
                if (root/name/"alias.json").exists(): continue
                score(root,name,phase)
                print("Scored",name,phase,flush=True)
    else:
        from whole_map_report import report
        report(root,cfg)


if __name__=="__main__": main()
