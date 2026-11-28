"""Frozen six-bearing T2 experiment. Retain unsuccessful attempts, not just scored routes."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
RESULTS=HERE.parents[1]/"results"
BEARINGS=(0,30,60,90,120,150)


def run(out):
    out.mkdir(parents=True,exist_ok=False)
    reference=RESULTS/"case1_t2_uniform_2m"
    control=json.loads((reference/"score.json").read_text())
    protocol=dict(bearings_cw_grid_north_deg=BEARINGS,spacing_m=2.0,phase=0,subdivision=4,
                  time_budget_s=control["modeled_seconds"],primary_across_overlap=.60,
                  sensitivity_across_overlap=[.55,.65],reference=str(reference),
                  primary="One connected mosaic over the entire requested horizontal AOI; require a complete route under the modeled time budget. Route clearance is a separate hard admissibility check.")
    (out/"protocol.json").write_text(json.dumps(protocol,indent=2)+"\n")
    failed=[]
    for bearing in BEARINGS:
        if bearing==150:
            print("150 deg: reuse scored reference, checked in comparison report.",flush=True)
            continue
        folder=out/f"bearing_{bearing:03d}"
        folder.mkdir()
        print(f"{bearing} deg: building and scoring complete route",flush=True)
        steps=[("prepare",["prepare_spacing.py","--out",str(folder/"mission"),"--spacing","2","--bearing",str(bearing)]),
               ("score",["run.py","--out",str(folder),"--route-study",str(folder/"mission"),
                         "--overlap-sensitivity","0.55","0.65"])]
        for name,(script,*args) in steps:
            with (folder/f"{name}.log").open("w") as log:
                task=subprocess.run([sys.executable,"-Bu",HERE/script,*args],stdout=log,stderr=subprocess.STDOUT)
            if task.returncode:
                failed.append((bearing,name))
                print(f"{bearing} deg: {name} failed; see {folder/name}.log",flush=True)
                break
        else:
            score=json.loads((folder/"score.json").read_text())
            print(f"{bearing} deg: {score['modeled_seconds']/3600:.3f} h; "
                  f"connected {100*score['best_plan_fraction']:.2f}%",flush=True)
    if failed:
        raise RuntimeError(f"Incomplete sweep; failed stages: {failed}")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=RESULTS/"case1_t2_headings")
    run(p.parse_args().out.resolve())
