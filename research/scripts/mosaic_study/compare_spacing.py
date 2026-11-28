"""Compare complete missions and their largest supported mosaic on identical map axes."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import rasterio

from run import DOCS


def read(path):
    return json.loads(path.read_text())


def compare(root):
    cases=[root/"control_4m",root]
    old=DOCS/"results/case1_t2_uniform"
    control=read(cases[0]/"score.json")
    archived=read(old/"score.json")
    for key in ("best_plan_fraction","bounded_plan_fraction","pooled_plan_fraction",
                "cross_links","along_links","target_plan_area_m2"):
        if not np.isclose(control[key],archived[key],rtol=0,atol=1e-10):
            raise ValueError(f"Regenerated control disagrees for {key}")
    prev=DOCS/"results/case1_timed_speed_pilot"
    with np.load(prev/"uniform_fast_schedule.npz") as a,np.load(cases[0]/"mission/clock.npz") as b:
        for key in ("t","xy","pitch","supported"):
            np.testing.assert_allclose(a[key],b[key],atol=1e-7,rtol=0)
    with np.load(prev/"credit_boxes/uniform_fast_state.npz") as a,np.load(cases[0]/"mission/clearance.npz") as b:
        np.testing.assert_array_equal(a["state"],b["state"])
    common=["task","mission","grid","camera","payload","native","optics"]
    rows=[]
    fig,axes=plt.subplots(2,2,figsize=(11,7),layout="constrained",sharex=True,sharey=True)
    mosaic_colors=["#edece9","#92a9bf","#02795d"]
    for j,case in enumerate(cases):
        score=read(case/"score.json")
        for key in common:
            if score["inputs"][key]["sha256"]!=control["inputs"][key]["sha256"]:
                raise ValueError(f"Inputs differ for {key}")
        route=read(case/"mission/route/global_route.json"); prep=read(case/"mission/preparation.json")
        step=route["configuration"]["survey_spacing_m"]
        with rasterio.open(case/"diagnostics.tif") as ds:
            reason=ds.read(1); south,west=ds.bounds.bottom,ds.bounds.left
            extent=[0,ds.bounds.right-west,0,ds.bounds.top-south]
        if j==0: mask=reason>=0
        else: np.testing.assert_array_equal(mask,reason>=0)
        arrays=route["length_by_kind_m"]
        adjacent=sum(p["accepted_pairs"]>0 for p in score["adjacent_pairs"])
        metrics=dict(spacing_m=step,strips=route["survey_strip_count"],survey_length_m=arrays["survey"],
                     link_length_m=sum(v for k,v in arrays.items() if k!="survey"),
                     complete_planar_length_m=route["complete_planar_length_m"],
                     modeled_time_h=score["modeled_seconds"]/3600,
                     positive_clearance_m=prep["station_m_by_clearance"]["bounded"],
                     nominal_margin_violation_m=prep["station_m_by_clearance"]["witness"],
                     unknown_clearance_m=prep["station_m_by_clearance"]["unknown"],
                     pooled_pct=100*score["pooled_plan_fraction"],one_mosaic_pct=100*score["best_plan_fraction"],
                     clearance_mosaic_pct=100*score["bounded_plan_fraction"],linked_adjacent_strips=adjacent,
                     adjacent_strip_pairs=len(score["adjacent_pairs"]),largest_gap_m2=score["largest_gap_plan_area_m2"])
        rows.append(metrics)
        header=f"{step:.0f} m spacing"
        xy=pd.read_csv(case/"mission/stations.csv")
        a,b=axes[:,j]
        with rasterio.open(score["inputs"]["grid"]["path"]) as ds:
            a.imshow(np.where(ds.read(2)>0,ds.read(1),np.nan),extent=extent,interpolation="nearest",cmap="Greys",alpha=.35)
        for is_strip,color in [(False,"#b2531a"),(True,"#235978")]:
            show=(xy.kind=="survey")==is_strip
            a.plot(np.where(show,xy.east_m-west,np.nan),xy.north_m-south,color=color,lw=.52)
        a.set_title(f"{header}: {metrics['strips']} strips, {metrics['modeled_time_h']:.2f} h")
        b.imshow(np.ma.masked_where(~mask,np.where(reason==8,2,np.where(reason==7,1,0))),
                 extent=extent,vmin=-.5,vmax=2.5,cmap=ListedColormap(mosaic_colors),interpolation="nearest")
        b.set_title(f"Largest connected mosaic: {metrics['one_mosaic_pct']:.1f}%")
        b.set_xlabel("Local east (m)")
        for ax in (a,b):
            ax.set_aspect("equal"); ax.set_xlim(-12,extent[1]+12); ax.set_ylim(-12,extent[3]+12)
    for ax in axes[:,0]: ax.set_ylabel("Local north (m)")
    axes[0,0].legend(handles=[Line2D([],[],color=c,label=t) for c,t in
                              [("#235978","Survey"),("#b2531a","Turns and transfers")]],loc="lower left",fontsize=8)
    axes[1,0].legend(handles=[Patch(facecolor=c,label=t) for c,t in zip(mosaic_colors,
                        ["Other / unknown","Multiple views only","One connected mosaic"])],
                        loc="lower left",fontsize=8)
    fig.savefig(root/"spacing_comparison.png",dpi=190)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(root/"comparison.csv",index=False)
    pd.DataFrame(read(root/"score.json")["adjacent_pairs"]).to_csv(root/"strip_overlap.csv",index=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=DOCS/"results/case1_t2_uniform_2m")
    compare(parser.parse_args().root)
