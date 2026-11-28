"""Diagnostic counterfactual: can vertical changes alone reconcile sonar and hull?"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from run import DOCS, Experiment, digest, write


def bounded_lift(s, reserve, cap, grade):
    # Minimal slope-limited majorant anticipates a needed lift. The upper
    # envelope also forces zero at the gates and whenever support runs out.
    valid=np.isfinite(reserve)
    wanted=np.where(valid,np.maximum(0.,.02-reserve),0.)
    ceiling=np.where(valid,cap,0.);ceiling[[0,-1]]=0.
    for indices,direction in [(range(1,len(s)),1),(range(len(s)-2,-1,-1),-1)]:
        for i in indices:
            j=i-direction;change=grade*abs(s[i]-s[j])
            wanted[i]=max(wanted[i],wanted[j]-change)
            ceiling[i]=min(ceiling[i],ceiling[j]+change)
    return np.minimum(wanted,ceiling)


def run(planner,study,parent,out):
    out.mkdir(parents=True,exist_ok=False)
    ex=Experiment(planner,study,out)
    source=parent/"targeted_schedule.npz"; screening=parent/"clearance/targeted.npz"
    with np.load(source) as d: ref=dict(d)
    with np.load(screening) as d: robust=d["robust_lower_margin_m"]; witness=d["witness_margin_m"]
    z=ex.height(*ex.xy.T,ex.h,ref["pitch"])
    ds=np.diff(ex.s); v=ref["v"]
    weights=np.r_[ds[0],ds[1:]+ds[:-1],ds[-1]]/2
    rows=[];grade=.25
    write(out/"settings.json",dict(source_hashes={str(p):digest(p) for p in (source,screening,Path(__file__))},
         nominal_extra_grade_m_per_m=grade,margin_numerical_guard_m=.02,
         scope="acquisition gates unchanged; retain targeted XY, pitch policy and speed; change height only"))
    for name,cap in [("lift_capped",ex.tol),("lift_clearance_first",np.inf)]:
        lift=bounded_lift(ex.s,robust,cap,grade)
        sch=dict(ref,lift=lift)
        dist=np.where(ref["supported"],np.hypot(ds,np.diff(z+lift)),ds)
        dt=2*dist/(v[:-1]+v[1:])
        sch.update(dist=dist,dt=dt,t=np.r_[0,np.cumsum(dt)],
                   max_slew=np.max(np.abs(np.rad2deg(np.diff(ref["pitch"])))/dt),
                   max_accel=np.max(abs(np.diff(v))/dt))
        safe=np.isfinite(robust)&(robust+lift>0)
        violation=np.isfinite(witness)&(witness+lift<0)
        assert not np.any(safe&violation)
        np.savez_compressed(out/(name+"_profile.npz"),s=ex.s,lift=lift,bounded_pass=safe,
                            nominal_violation=violation)
        for phase in ex.cfg["evaluation_phases_s"]:
            row,_=ex.evaluate(name,sch,phase)
            row.update(maximum_lift_m=lift.max(),bounded_pass_m=weights@safe,
                       nominal_violation_m=weights@violation,unknown_full_support_m=weights@~np.isfinite(robust))
            rows.append(row)
            pd.DataFrame(rows).to_csv(out/"lift_scores.csv",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("planner","run-dir","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    a=p.parse_args();run(a.planner,a.study,a.run_dir,a.out)
