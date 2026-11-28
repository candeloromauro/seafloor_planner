"""Repeat the frozen speed-selection rule using only clearance-supported training pings."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from run import DOCS,Experiment,read,write,select_blocks
from box_cells import Subcells


def run(planner,study,parent,out):
    out.mkdir(parents=True,exist_ok=False)
    ex=Experiment(planner,study,out)
    vehicle_path=planner/"config/shared/equipment/vehicles/rov_lass.json"
    vehicle=read(vehicle_path);hull=read(vehicle_path.parent/vehicle["hull_geometry_file"]["value"])
    min_z=-Subcells(ex.grid,2).clearance(np.column_stack((ex.xy,np.zeros(len(ex.s)))),
                                         ex.h,vehicle,hull,True)
    def credible(sched):
        z=ex.height(*ex.xy.T,ex.h,sched["pitch"])
        return z>min_z
    rows=[]
    def evaluate(name,sched,phase):
        row,result=ex.evaluate(name,sched,phase,acquisition_mask=credible(sched))
        rows.append(row)
        pd.DataFrame(rows).to_csv(out/"guarded_speed.csv",index=False)
        return result
    train=ex.cfg["training_phase_s"]
    with np.load(parent/"uniform_fast_schedule.npz") as data: fast=dict(data)
    with np.load(parent/"uniform_slow_schedule.npz") as data: slow=dict(data)
    base=evaluate("guarded_fast",fast,train)
    alt=evaluate("guarded_slow",slow,train)
    counts,block=select_blocks(ex,base,alt)
    threshold=ex.cfg["minimum_recoverable_bins_per_block"]
    ids=np.flatnonzero(counts>=threshold)
    info=dict(training_recoverable_bins_at_allowed_stations=int(counts.sum()),
              threshold=threshold,block_ids=ids.tolist(),block_width_m=ex.cfg["control_block_m"])
    if not len(ids):
        write(out/"selection.json",info)
        return
    selected=ex.schedule(ex.slow,np.isin(block,ids))
    goal=selected["t"][-1]
    speed=brentq(lambda v:ex.schedule(v,ex.allowed)["t"][-1]-goal,ex.slow,ex.base,xtol=1e-9)
    matched=ex.schedule(speed,ex.allowed)
    assert abs(matched["t"][-1]-goal)<.01
    info.update(matched_speed_mps=speed,added_seconds=goal-fast["t"][-1])
    write(out/"selection.json",info)
    for phase in ex.cfg["evaluation_phases_s"]:
        for name,sched in [("guarded_targeted",selected),("guarded_matched",matched)]:
            evaluate(name,sched,phase)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("planner","run-dir","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    a=p.parse_args();run(a.planner,a.study,a.run_dir,a.out)
