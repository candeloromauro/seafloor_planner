"""Verify the experiment tables against the saved hit maps and plot the comparison."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from scipy import ndimage as ndi
from run import DOCS,Surface,read,write,digest


def report(path,study):
    grid=Surface(study/"screen_grid.tif")
    target=grid.target.astype(bool)
    core=np.zeros_like(target)
    ids=pd.read_csv(study/"regions/knoll_candidates.csv").query("status=='selected'").id
    cells=pd.read_csv(study/"regions/knoll_cells.csv").query("layer=='core'")
    cells=cells[cells.id.isin(ids)];core[cells.row,cells.col]=True
    assert np.all(target[core])
    phase=read(Path(__file__).with_name("protocol.json"))["evaluation_phases_s"]
    arm_scores=[]
    for folder,table in [(path,"scores.csv"),(path/"lift","lift_scores.csv")]:
        frame=pd.read_csv(folder/table)
        for i,r in frame.iterrows():
            with np.load(folder/f"{r.arm}_{r.phase:g}.npz") as data: obs=data["observations"]
            passed=(obs[:,:,1]<=1)&target
            bad=np.isfinite(obs[:,:,1])&~passed&target
            assert passed.sum()==r.pass_bins and bad.sum()==r.scored_fail
            assert r.pass_bins+r.unknown+r.scored_fail==target.sum()
            cc,n=ndi.label(target&~passed,np.ones((3,3),int))
            assert r.largest_gap_m2==np.bincount(cc.ravel())[1:].max()*abs(grid.affine.a*grid.affine.e)
            frame.loc[i,["core_n","core_pass","core_footprint_impossible_in_scored_views"]]=[
                core.sum(),(passed&core).sum(),(core&bad&(obs[:,:,5]>1)).sum()]
        # Reaggregate the selected boulder from saved per-bin observations;
        # this also fixes the all-candidate-core count in the initial pilot.
        frame.to_csv(folder/table,index=False)
        arm_scores.append(frame[frame.phase.isin(phase)])
    scores=pd.concat(arm_scores)
    base=scores[scores.arm=="uniform_fast"].set_index("phase")
    scores["added_minutes"]=(scores.seconds-scores.phase.map(base.seconds))/60
    scores["unknown_clock_seconds"]=scores.seconds-scores.supported_seconds
    assert np.ptp(scores.unknown_clock_seconds)<1e-5
    scores.to_csv(path/"heldout_results.csv",index=False)
    summary=scores.groupby("arm").agg(extra_min=("added_minutes","mean"),pass_min=("pass_pct","min"),
            pass_max=("pass_pct","max"),gap_min=("largest_gap_m2","min"),gap_max=("largest_gap_m2","max"),
            core_min=("core_pass","min"),core_max=("core_pass","max"),core_n=("core_n","first"))
    summary.to_csv(path/"summary.csv")
    pair=[]
    def mask(arm,phase):
        with np.load(path/f"{arm}_{phase:g}.npz") as f:return f["observations"][:,:,1]<=1
    wins=[];losses=[]
    for name,uniform in [("targeted","targeted_matched"),("focused","focused_matched"),("terrain_only","targeted_matched")]:
        for p in phase:
            a,b=mask(name,p),mask(uniform,p)
            ra=scores[(scores.arm==name)&(scores.phase==p)].iloc[0]
            rb=scores[(scores.arm==uniform)&(scores.phase==p)].iloc[0]
            assert abs(ra.seconds-rb.seconds)<.01
            pair.append(dict(arm=name,uniform=uniform,phase=p,additional_bins=int((a&~b).sum()),
                             lost_bins=int((b&~a).sum()),net_gain_bins=int(a.sum()-b.sum()),
                             cubic_speed_proxy_pct=100*(ra.cubic_speed_integral/rb.cubic_speed_integral-1)))
            if name=="targeted":
                wins.append(a&~b);losses.append(b&~a)
    pd.DataFrame(pair).to_csv(path/"matched_pairs.csv",index=False)
    ref=np.load(path/"targeted_schedule.npz")
    xy=ref["xy"];speed=ref["v"]
    evidence=np.load(path/"clearance/targeted.npz")["state"]
    origin=np.array([grid.affine.c,grid.affine.f+grid.z.shape[0]*grid.affine.e])
    xy=xy-origin
    extent=[0,grid.z.shape[1]*grid.affine.a,0,-grid.z.shape[0]*grid.affine.e]
    fig,axs=plt.subplots(2,2,figsize=(11,8),layout="constrained")
    ax=axs[0,0]
    colors={"uniform_fast":"#50555b","targeted_matched":"#80858a","uniform_slow":"#666a70",
            "focused":"#668a24","targeted":"#007a62","terrain_only":"#d56c25"}
    labels=["Fast uniform","Equal-time uniform","Slow uniform","Focused","Targeted","Terrain only"]
    for (arm,color),label in zip(colors.items(),labels):
        row=summary.loc[arm]; ax.scatter(row.extra_min,(row.pass_min+row.pass_max)/2,
               s=65,color=color,label=label,marker="s" if ("uniform" in arm or "matched" in arm) else "o")
    ax.set(xlabel="Extra modeled minutes vs. nominal uniform",ylabel="Passing target bins [%]",
           title="A. Where is slowing worthwhile?");ax.grid(alpha=.16)
    ax.legend(loc="lower right",fontsize=8,ncol=2)
    def terrain(ax,title):
        ax.imshow(np.where(target,grid.z,np.nan),extent=extent,cmap="Greys",alpha=.35)
        ax.set(aspect="equal",xlabel="Local east [m]",ylabel="Local north [m]",title=title)
    ax=axs[0,1];terrain(ax,"B. Targeted slowing vs. equal-time uniform")
    ax.plot(*xy.T,color=".55",lw=.35)
    ax.plot(*np.where((speed<.1999)[:,None],xy,np.nan).T,color="#2841a0",lw=1.1)
    for masks,color in [(wins,"#00865d"),(losses,"#ce452d")]:
        data=np.ma.masked_where(~np.logical_and.reduce(masks),np.ones_like(target))
        ax.imshow(data,extent=extent,cmap=ListedColormap([color]),interpolation="nearest")
    ax.legend(handles=[Line2D([],[],color=c,lw=2,label=l) for c,l in
              [("#2841a0","Slow intervals"),("#00865d","Gained in both phases"),("#ce452d","Lost in both")]],
              loc="lower right",fontsize=7)
    ax=axs[1,0];terrain(ax,"C. Clearance evidence on the targeted route")
    for state,color,label in [(2,"#adabb0","Unassessed"),(4,"#e5ac4b","Inconclusive"),
                              (3,"#568d83","Bounded pass"),(1,"#bc2a34","Nominal violation")]:
        ax.plot(*np.where((evidence==state)[:,None],xy,np.nan).T,lw=1.05,color=color,label=label)
    ax.legend(loc="lower right",fontsize=7,ncol=2)
    for map_ax in (axs[0,1],axs[1,0]):
        map_ax.set(xlim=(xy[:,0].min()-2,xy[:,0].max()+2),ylim=(xy[:,1].min()-2,xy[:,1].max()+2))
    ax=axs[1,1]
    series=["targeted","lift_capped","lift_clearance_first"]
    hull=pd.read_csv(path/"clearance/clearance.csv").query("arm=='targeted' and nominal_step_m==0.125")
    y=[hull.nominal_violation_m.iloc[0]]+[scores.query("arm==@n").nominal_violation_m.iloc[0] for n in series[1:]]
    ax.bar(np.arange(3),y,color=["#65747e","#43877b","#bf8150"],width=.6)
    for i,n in enumerate(series):
        ax.text(i,y[i]+2,f"{summary.loc[n,'pass_min']:.1f}% pass",ha="center",fontsize=9)
    ax.set(xticks=range(3),xticklabels=["Original height","+0.30 m cap","Clearance first"],
           ylabel="Nominal margin violation [station-weighted m]",ylim=(0,max(y)*1.18),
           title="D. Raising the vehicle alone costs mapping quality")
    fig.savefig(path/"case1_decision.png",dpi=180)
    plt.close(fig)
    write(path/"report_checks.json",dict(selected_core_bins=int(core.sum()),target_bins=int(target.sum()),
          audited_score_maps=len(pd.read_csv(path/"scores.csv"))+len(pd.read_csv(path/"lift/lift_scores.csv")),
          unknown_clock_seconds=float(scores.unknown_clock_seconds.iloc[0]),report_source_sha256=digest(Path(__file__))))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("path",type=Path)
    p.add_argument("--study",type=Path,default=DOCS/"results/case1_simplified_t1_global")
    a=p.parse_args();report(a.path,a.study)
