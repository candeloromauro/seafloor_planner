"""Summarize paired Case 1 replays; fail on missing runs or an unequal target."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import rasterio

from score_pivots import phases
from original_surface import SIMPLE, core
from pivot_routes import CASES, CONTROLS, DOCS


def read(p):
    return json.loads(p.read_text())


def collect(root):
    rows=[]
    common_inputs=None
    arms={"simplified":CASES+CONTROLS,"transfer":CASES+CONTROLS,
          "refit":("B","C","C_contour","O","T","A_order_O"),"moving":("A","O")}
    for arm,cases in arms.items():
        for name in cases:
            d=(DOCS/"results/case1_t2_pivots" if arm=="simplified" else root/arm)/name
            prep=read(d/"mission/preparation.json")
            for phase in phases("O" if name=="A_order_O" else name):
                s=read(d/"timed"/f"phase_{int(phase*100):02d}"/"score.json")
                assert s["phase"]==phase and not s["ideal_pivots"] and s["spatial_cross_pass"]
                hashes=[s["inputs"][k]["sha256"] for k in ("task","mission","camera","payload","optics","native")]
                if common_inputs is None: common_inputs=hashes
                assert hashes==common_inputs, "Sensor, mission or ray model changed"
                sen={v["across_min"]:100*v["best_plan_fraction"] for v in s["overlap_sensitivity"]}
                row=dict(arm=arm,route=name,phase=phase,target_m2=s["target_plan_area_m2"],
                         hours=s["modeled_seconds"]/3600,mosaic_pct=100*s["best_plan_fraction"],
                         pooled_pct=100*s["pooled_plan_fraction"],bounded_pct=100*s["bounded_plan_fraction"],
                         detected_core_pct=100*s["best_single_component_feature_fraction"],
                         shared_core_pct=100*s.get("comparison_core_fraction",s["best_single_component_feature_fraction"]),
                         main55_pct=sen[.55],main65_pct=sen[.65])
                if arm=="moving":
                    row.update(margin_m=prep["station_m_by_clearance"]["witness"],
                               contact_m=prep["nominal_physical_contact_witness_m"],unknown_m=prep["station_m_by_clearance"]["unknown"])
                else:
                    row.update(margin_m=prep["margin_witness_m"],contact_m=prep["bare_contact_witness_m"],
                               unknown_m=prep["unknown_m"],pivot_margin_s=prep["pivot_margin_witness_s"],
                               pivot_unknown_s=prep["pivot_unknown_s"],links_m=prep["connection_m"],pivots=prep["pivot_count"])
                rows.append(row)
    data=pd.DataFrame(rows)
    assert data.target_m2.nunique()==1
    data.to_csv(root/"comparison.csv",index=False,float_format="%.6f")
    return data


def figure(root,df):
    # Same color scale and origin; outline is the independently detected boulder.
    fig,axs=plt.subplots(2,3,figsize=(12,6.5),layout="constrained")
    maps=[]
    for folder in (SIMPLE,root/"surface"):
        with rasterio.open(folder/"screen_grid.tif") as ds:
            z,tar,support=ds.read(); z[tar==0]=np.nan
            maps.append((z,tar,support,core(folder/"regions",z.shape)[0]))
            w=ds.width*ds.transform.a;h=-ds.height*ds.transform.e
    assert all(np.array_equal(maps[0][i],maps[1][i]) for i in (1,2))
    lo,hi=np.nanpercentile(np.stack([m[0] for m in maps]),[1,99])
    for i,title in enumerate(["Simplified terrain","Original bathymetry","Original minus simplified"]):
        ax=axs[0,i];z=maps[i][0] if i<2 else maps[1][0]-maps[0][0]
        im=ax.imshow(z,extent=(0,w,0,h),cmap="viridis" if i<2 else "RdBu_r",
                     vmin=lo if i<2 else -1.25,vmax=hi if i<2 else 1.25,interpolation="nearest")
        if i<2:
            ax.contour(maps[i][3],levels=[.5],origin="upper",extent=(0,w,0,h),colors="white",linewidths=.85)
        ax.set(title=title,xlabel="Local east (m)",ylabel="Local north (m)")
        ticks=np.linspace(np.ceil(lo/2)*2,np.floor(hi/2)*2,3) if i<2 else [-1,0,1]
        fig.colorbar(im,ax=ax,orientation="horizontal",shrink=.72,pad=.08,ticks=ticks,
                     format="%.0f",label="Elevation (m)" if i<2 else "Elevation difference (m)")
    keys=[("transfer","A"),("transfer","A_order"),("refit","O"),("refit","T"),("refit","C")]
    labels=["Adjacent strips","Same strips, prior order","Strips + boulder orbit","Strips + cross-pass","Regional fall-line strips"]
    colors=["#727981","#14747d"]
    for col,(metric,title) in enumerate([("mosaic_pct","AOI in one mosaic (%)"),
                                         ("shared_core_pct","Shared boulder footprint in one mosaic (%)"),
                                         ("margin_m","Travel with a clearance-margin violation (m)")]):
        ax=axs[1,col]
        for j,(arm,name) in enumerate(keys):
            for k,group in enumerate(["simplified",arm]):
                vals=df.loc[(df.arm==group)&(df.route==name),metric].to_numpy()
                y=j+(-.11 if k==0 else .11)
                ax.plot([vals.min(),vals.max()],[y,y],color=colors[k],lw=2.5)
                ax.scatter(vals.mean(),y,s=22,color=colors[k],label=["Simplified","Original"][k] if j==0 else None)
        ax.set_yticks(range(len(keys)),labels if col==0 else [])
        ax.invert_yaxis();ax.set_xlabel(title,wrap=True);ax.grid(axis="x",alpha=.2);ax.set_xlim(left=0)
        if col==0:ax.legend(fontsize=8)
    fig.savefig(root/"case1_original_comparison.png",dpi=180)
    plt.close(fig)


def cross_pass_figure(root):
    """Show both the physical route and the effect of the trigger phase."""
    fig,axs=plt.subplots(2,3,figsize=(11.5,5.8),layout="constrained",sharex=True,sharey=True)
    colors=["#d2ccc3","#93afbc","#0b715f"]
    with rasterio.open(root/"surface/screen_grid.tif") as ds:
        z=ds.read(1);bounds=ds.bounds; target=ds.read(2)>0
    w,h=bounds.right-bounds.left,bounds.top-bounds.bottom
    extent=(0,w,0,h); shift=np.array([bounds.left,bounds.bottom])
    for row,(group,name) in enumerate([("transfer","A"),("refit","T")]):
        route=root/group/name
        ax=axs[row,0]
        ax.imshow(np.where(target,z,np.nan),extent=extent,cmap="Greys",alpha=.65)
        for p in read(route/"mission/route/global_route.json")["pieces"]:
            v=np.array([p["curve"]["start"],p["curve"]["end"]])-shift
            tie=p["kind"]=="survey" and p["block"]==-2
            ax.plot(*v.T,color="#ba4128" if tie else ("#246681" if p["kind"]=="survey" else "#606066"),
                    lw=1.5 if tie else .55,ls="-" if p["kind"]=="survey" else ":",
                    zorder=3 if tie else 2)
        ax.set_title(["Uniform adjacent pivots","Uniform + measured cross-pass"][row])
        for col,phase in enumerate([0,50],1):
            folder=route/"timed"/f"phase_{phase:02d}"
            with rasterio.open(folder/"diagnostics.tif") as ds:
                views=ds.read(ds.descriptions.index("usable_views")+1)
                best=ds.read(ds.descriptions.index("best_mosaic")+1)>0
            classes=np.ma.masked_where(views<0,np.where(best,2,np.where(views>=2,1,0)))
            axs[row,col].imshow(classes,extent=extent,cmap=ListedColormap(colors),
                                interpolation="nearest",vmin=0,vmax=2)
            pct=100*read(folder/"score.json")["best_plan_fraction"]
            axs[row,col].set_title(f"Trigger phase {phase/100:g}: {pct:.1f}% in one mosaic")
        ax.set_ylabel("Local north (m)")
    for ax in axs[-1]: ax.set_xlabel("Local east (m)")
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,["Fewer than two usable views",
               "Repeated views, outside main mosaic","Main connected mosaic"])],
               loc="outside lower center",ncols=3,frameon=False)
    fig.savefig(root/"original_cross_pass.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    root=p.parse_args().out;figure(root,collect(root));cross_pass_figure(root)
