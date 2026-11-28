"""How much mapping credit survives once the pose must pass the hull screen?"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from run import DOCS,Experiment,write,digest


def run(planner,study,parent,evidence,out):
    out.mkdir(parents=True,exist_ok=False)
    ex=Experiment(planner,study,out)
    rows=[];inputs={}
    for arm in ("targeted","targeted_matched"):
        sch_file=parent/(arm+"_schedule.npz")
        states_file=evidence/(arm+"_state.npz")
        with np.load(sch_file) as data:sch=dict(data)
        with np.load(states_file) as data:state=data["state"]
        for f in (sch_file,states_file):inputs[str(f)]=digest(f)
        for policy,mask in [("no_known_violation",state!=1),("bounded_only",state==3)]:
            for phase in ex.cfg["evaluation_phases_s"]:
                name=arm+"_"+policy
                row,result=ex.evaluate(name,sch,phase,acquisition_mask=mask)
                with np.load(parent/f"{arm}_{phase:g}.npz") as f: original=f["observations"]
                if np.any((result[:,:,1]<=1)&(original[:,:,1]>1)):
                    raise AssertionError("Removing acquisition stations gained a passing bin")
                row.update(base_arm=arm,policy=policy)
                rows.append(row)
                pd.DataFrame(rows).to_csv(out/"conditional_mapping.csv",index=False)
    # Some difficult central targets may already be observable with a noncentral
    # beam from an entirely different strip; test actual replay credit per bin.
    local=pd.read_csv(parent/"views_refined/target_views.csv")
    bins=np.unique(local.target_bin.to_numpy(int))
    counts=[]
    for arm in ("targeted","targeted_matched"):
        for phase in ex.cfg["evaluation_phases_s"]:
            for policy in ("all","no_known_violation","bounded_only"):
                path=parent/f"{arm}_{phase:g}.npz" if policy=="all" else out/f"{arm}_{policy}_{phase:g}.npz"
                with np.load(path) as f:passed=(f["observations"][:,:,1].ravel()[bins]<=1).sum()
                counts.append(dict(arm=arm,phase=phase,policy=policy,targets=len(bins),passed=passed))
    pd.DataFrame(counts).to_csv(out/"difficult_targets.csv",index=False)
    write(out/"settings.json",dict(inputs=inputs,scope="station-conditioned acquisition, not route execution permission"))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("planner","run-dir","evidence","out"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    a=p.parse_args();run(a.planner,a.study,a.run_dir,a.evidence,a.out)
