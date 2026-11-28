"""Transfer fixed slow intervals to a coarser pose grid; do not refit them."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from run import DOCS,Experiment,digest,write


def run(planner,study,parent,out,step):
    out.mkdir(parents=True,exist_ok=False)
    ex=Experiment(planner,study,out,pose_step=step)
    counts_file=parent/"training_block_counts.csv"
    counts=pd.read_csv(counts_file)
    block=np.floor(ex.s/ex.cfg["control_block_m"]).astype(int)
    targeted=ex.schedule(ex.slow,counts.recovered_bins.to_numpy()[block]>=ex.cfg["minimum_recoverable_bins_per_block"])
    goal=targeted["t"][-1]
    speed=brentq(lambda v:ex.schedule(v,ex.allowed)["t"][-1]-goal,ex.slow,ex.base,xtol=1e-9)
    matched=ex.schedule(speed,ex.allowed)
    assert abs(matched["t"][-1]-goal)<.01
    rows=[]
    for phase in ex.cfg["evaluation_phases_s"]:
        for name,sched in [("targeted",targeted),("targeted_matched",matched)]:
            row,_=ex.evaluate(name,sched,phase)
            rows.append(row)
            pd.DataFrame(rows).to_csv(out/"sensitivity.csv",index=False)
    write(out/"settings.json",dict(pose_step_m=step,matched_speed_mps=speed,
                                   frozen_selection_sha256=digest(counts_file),code_sha256=digest(Path(__file__))))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("planner","run-dir","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    p.add_argument("--step",type=float,choices=[.25,.0625],default=.25)
    a=p.parse_args();run(a.planner,a.study,a.run_dir,a.out,a.step)
