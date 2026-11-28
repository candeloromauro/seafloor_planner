"""Repeat the Case 1 study in a fresh directory. Existing runs are not overwritten."""
import argparse
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent


def run(planner,study,out):
    if out.exists():
        raise FileExistsError("Choose a new output directory")
    common=["--planner",planner,"--study",study]
    def step(script,*args):
        print(f"Running {script}",flush=True)
        subprocess.run([sys.executable,HERE/script,*args],check=True)
    step("run.py",*common,"--out",out)
    args=common+["--run-dir",out]
    step("clearance.py",*args,"--out",out/"clearance")
    step("lift.py",*args,"--out",out/"lift")
    step("refine_route.py",*args,"--out",out/"credit_boxes")
    step("local_views.py",*args,"--out",out/"views_refined")
    step("credit.py",*args,"--evidence",out/"credit_boxes","--out",out/"conditional")
    step("guarded_training.py",*args,"--out",out/"guarded_training")
    for spacing,name in [(".25","sensitivity"),(".0625","sensitivity_fine")]:
        step("sensitivity.py",*args,"--step",spacing,"--out",out/name)
    step("report.py",out,"--study",study)
    step("coupled_report.py",out,"--study",study)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--planner",required=True,type=Path)
    p.add_argument("--study",type=Path,default=HERE.parents[1]/"results/case1_simplified_t1_global")
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();run(a.planner.resolve(),a.study.resolve(),a.out.resolve())
