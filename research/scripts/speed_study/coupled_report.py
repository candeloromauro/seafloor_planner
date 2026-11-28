"""Build the paper-facing audit of time, acoustic quality and clearance together."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from run import DOCS,Surface,read,write


def report(path,study):
    cols=["arm","phase","pass_bins","pass_pct","seconds","largest_gap_m2"]
    full=pd.read_csv(path/"heldout_results.csv").query("arm in ('targeted','targeted_matched')")[cols].copy()
    full["policy"]="all"
    cond=pd.read_csv(path/"conditional/conditional_mapping.csv")
    cond["arm"]=cond.base_arm
    score=pd.concat([full,cond[cols+["policy"]]],ignore_index=True)
    pairs=score.pivot(index=["policy","phase"],columns="arm",values=["pass_bins","pass_pct","seconds"])
    assert (abs(pairs.seconds.targeted-pairs.seconds.targeted_matched)<.01).all()
    net=pairs.pass_bins.targeted-pairs.pass_bins.targeted_matched
    net.rename("net_additional_bins").to_csv(path/"conditional_gain.csv")
    phases=np.sort(full.phase.unique())
    grids=[]
    for step,frame in [(0.25,pd.read_csv(path/"sensitivity/sensitivity.csv")),
                       (.125,full),(.0625,pd.read_csv(path/"sensitivity_fine/sensitivity.csv"))]:
        p=frame.pivot(index="phase",columns="arm",values=["pass_bins","seconds"])
        assert(abs(p.seconds.targeted-p.seconds.targeted_matched)<.01).all()
        for phase in phases:grids.append(dict(pose_grid_m=step,phase=phase,
                                       net_additional_bins=int((p.pass_bins.targeted-p.pass_bins.targeted_matched)[phase])))
    pd.DataFrame(grids).to_csv(path/"grid_sensitivity.csv",index=False)
    route=pd.read_csv(path/"credit_boxes/oriented_clearance.csv")
    r=route.query("arm=='targeted' and subdivision==2").iloc[0]
    assert abs(r.certified_under_bounds_m+r.unsupported_m+r.inconclusive_m+r.nominal_violation_m-2848.772)<.01
    fig,ax=plt.subplots(1,2,figsize=(11.2,4.6),layout="constrained")
    levels=["all","no_known_violation","bounded_only"]
    x=np.arange(len(levels)); w=.33
    for arm,shift,color,label in [("targeted_matched",-w/2,"#848b93","Uniform speed"),("targeted",w/2,"#157e70","Targeted slowing")]:
        y=score[score.arm==arm].groupby("policy").pass_pct.mean().loc[levels]
        bars=ax[0].bar(x+shift,y,width=w,color=color,label=label)
        ax[0].bar_label(bars,fmt="%.2f",fontsize=8,padding=2)
    ax[0].set(xticks=x,xticklabels=["All modeled\nobservations","Exclude witnessed\nviolations","Only bounded-\nclearance poses"],
              ylabel="Passing bins / requested AOI [%]",ylim=(0,106),title="A. Mapping gain depends on clearance evidence")
    ax[0].legend(loc="upper center",bbox_to_anchor=(.5,-.15),ncol=2,frameon=False,fontsize=8)
    local=pd.read_csv(path/"views_refined/view_summary.csv").query("heading_step_deg==15").set_index("arm")
    for arm,shift,color,label in [("same_heading",-w/2,"#848b93","Maintain heading"),("free_heading",w/2,"#267a9b","Allow new heading")]:
        series=local.loc[arm,["acoustic_only","nominal_box","bounded_box"]].to_numpy(float)
        bars=ax[1].bar(x+shift,series,width=w,color=color,label=label)
        ax[1].bar_label(bars,fmt="%d",fontsize=9,padding=2)
    ax[1].set(xticks=x,xticklabels=["Central-ray\nfootprint","Also clear\nnominal box","Also clear box\nwith uncertainty"],
              ylabel="Difficult targets with at least one modeled pose",ylim=(0,255),
              title="B. Alternative views of the same 233 targets")
    ax[1].legend(loc="upper center",bbox_to_anchor=(.5,-.15),ncol=2,frameon=False,fontsize=8)
    fig.savefig(path/"quality_and_clearance.png",dpi=180)
    plt.close(fig)
    # Count only executed acoustic replays. Restated tables are not new cases.
    tables=[path/"scores.csv",path/"lift/lift_scores.csv",path/"sensitivity/sensitivity.csv",
            path/"sensitivity_fine/sensitivity.csv",path/"conditional/conditional_mapping.csv",
            path/"guarded_training/guarded_speed.csv"]
    raw=[pd.read_csv(p) for p in tables]
    target=int(Surface(study/"screen_grid.tif").target.sum())
    for frame in raw:
        assert np.all(frame.pass_bins+frame.scored_fail+frame.unknown==target)
        assert (frame.max_slew_deg_s<=2.000001).all() and (frame.max_accel_mps2<=.050001).all()
    write(path/"suite_checks.json",dict(executed_acoustic_replays=sum(map(len,raw)),requested_bins=target,
          heldout_phases_s=phases.tolist(),matched_time_tolerance_s=.01,
          guarded_selection=read(path/"guarded_training/selection.json")))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("path",type=Path)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    a=p.parse_args();report(a.path,a.study)
