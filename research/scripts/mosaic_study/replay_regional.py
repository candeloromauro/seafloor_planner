"""Generate and score the simplified Case 1 paired regional experiment."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import rasterio
from heading_candidates import fit_axes

HERE=Path(__file__).resolve().parent
RESULTS=HERE.parents[1]/"results"
CASES=("A","B","C","D","C_contour","D_contour","O","T")
PHASE_FOLDERS={0:"",.25:"quarter_trigger",.5:"half_trigger",.75:"three_quarter_trigger"}


def phases(name):
    return tuple(PHASE_FOLDERS) if name in ("A","O","T") else (0,.5)


def mission_dir(out,name):
    return RESULTS/"case1_t2_headings/bearing_090/mission" if name=="A" else out/name/"mission"


def run(out,existing=False,extra_phases_only=False):
    base=RESULTS/"case1_simplified_t1_global"
    import csv
    with (base/"regions/knoll_candidates.csv").open() as handle:
        seed,=[row for row in csv.DictReader(handle) if row["status"]=="selected"]
    with rasterio.open(base/"regions/planning_labels.tif") as ds:
        i,j=np.where(ds.read(1)==int(seed["owner"]))
        x,y=ds.transform*(j+.5,i+.5)
    with rasterio.open(base/"screen_grid.tif") as ds:
        axes=fit_axes(x,y,ds.read(1)[i,j])
    out.mkdir(parents=True,exist_ok=existing)
    (out/"local_axes.json").write_text(json.dumps(axes,indent=2)+"\n")
    def invoke(folder,log,argv):
        with (folder/log).open("w") as f:
            subprocess.run([sys.executable,"-Bu",HERE/argv[0],*map(str,argv[1:])],
                           stdout=f,stderr=subprocess.STDOUT,check=True)
    for name in CASES:
        folder=out/name
        folder.mkdir(exist_ok=True)
        mission=mission_dir(out,name)
        if name!="A" and not existing:
            if name in ("O","T"):
                argv=["form_orbit_detour.py","--orbit-route",mission_dir(out,"D")/"route/global_route.json"]
                if name=="T": argv.append("--tie-strip")
            else:
                bearing=axes["contour_deg" if "contour" in name else "fall_line_deg"]
                argv=["regional_case1.py",name[0],"--local-bearing",round(bearing,3)]
            invoke(folder,"prepare.log",[*argv,"--out",mission])
        for phase in phases(name):
            if extra_phases_only and phase in (0,.5):
                continue
            dest=folder/PHASE_FOLDERS[phase]
            dest.mkdir(exist_ok=True)
            invoke(dest,"score.log",["run.py","--route-study",mission,"--out",dest,"--phase",phase,
                                     "--spatial-cross-pass","--case1-core","--overlap-sensitivity",.55,.65])
        print("Finished:", name,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--rescore",action="store_true",help="Reuse the prepared route directories and refresh scores")
    p.add_argument("--extra-phases-only",action="store_true",help="Add the two quarter-phase checks to an existing study")
    args=p.parse_args()
    run(args.out.resolve(),args.rescore or args.extra_phases_only,args.extra_phases_only)
