"""Audit the matched imaging inventory, compare clocks and plot the turn-mode results."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import rasterio

from pivot_routes import BASE, CASES, CONTROLS, DOCS, PRIOR, read
from score_pivots import phases

TITLES=dict(A="Uniform",B="Split, same bearing",C="Local fall line",C_contour="Local contours",
            D="Local fall line + orbit",D_contour="Local contours + orbit",O="Uniform + orbit",T="Uniform + tie strip")


def check_clock(m,prep):
    with np.load(m/"clock.npz") as c:
        dt,ideal=np.diff(c["t"]),np.diff(c["ideal_t"])
        pivot=c["interval_kind"]=="pivot"
        ds=np.linalg.norm(np.diff(c["xy"],axis=0),axis=1)
        assert np.all(dt>0) and np.all(ideal>=0)
        assert np.all((ideal==0)==pivot)
        assert np.all(ds[pivot]==0) and np.all(c["acquisition_leg"][pivot]==-1)
        assert np.isclose(ds.sum(),prep["connection_m"]+prep["survey_m"])
        assert np.isclose(dt[pivot].sum(),prep["pivot_s"])
        assert np.isclose(dt.sum(),ideal.sum()+prep["pivot_s"]+prep["translational_ramp_cost_s"])
        assert np.allclose(c["xy"][0],c["xy"][-1],atol=1e-7,rtol=0)
        assert np.isclose(c["pitch"][0],c["pitch"][-1])
        assert prep["max_yaw_rate_deg_s"]<=prep["yaw_speed_deg_s"]+1e-6


def route_figure(out):
    base=DOCS/"results/case1_simplified_t1_global"
    with rasterio.open(base/"screen_grid.tif") as ds:
        terrain=np.ma.masked_where(ds.read(2)==0,ds.read(1)); box=ds.bounds
    origin=np.array([box.left,box.bottom])
    extent=(0,box.right-box.left,0,box.top-box.bottom)
    fig,axes=plt.subplots(3,2,figsize=(10.5,9),layout="constrained")
    # Use the middle pair of adjacent lane endpoints to show the same turn site.
    native=read(out/"native/global_route.json")
    lanes=[p["curve"] for p in native["pieces"] if p["kind"]=="survey"]
    i=len(lanes)//2
    mid=(np.array(lanes[i]["end"])+lanes[i+1]["start"])/2-origin
    overview=(-8,extent[1]+8,-8,extent[3]+8)
    for r,(name,zoom) in enumerate([("A",overview),("A",(mid[0]-9,mid[0]+9,mid[1]-8,mid[1]+8)),("O",overview)]):
        old=BASE if name=="A" else PRIOR/name/"mission"
        for col,(m,ax) in enumerate(zip((old,out/name/"mission"),axes[r])):
            st=pd.read_csv(m/"stations.csv"); xy=st[["east_m","north_m"]].to_numpy()-origin
            ax.imshow(terrain,cmap="Greys",extent=extent,alpha=.42)
            segments=np.stack((xy[:-1],xy[1:]),axis=1)
            k=st.kind.to_numpy()[:-1]
            for mask,color in [(~np.isin(k,["survey","orbit"]),"#bf622d"),(k=="survey","#155571"),(k=="orbit","#047c59")]:
                ax.add_collection(LineCollection(segments[mask],colors=color,linewidths=.8 if r!=1 else 1.6))
            if col:
                events=read(m/"route/global_route.json")["stationary_yaws"]
                p=np.array([[e["x"],e["y"]] for e in events])-origin
                ax.scatter(*p.T,s=6 if r!=1 else 21,c="#81314a",zorder=4)
            if r!=1: ax.scatter(*xy[0],marker="D",s=23,facecolor="white",edgecolor="black",zorder=5)
            ax.axis(zoom); ax.set_aspect("equal")
            if r==0: ax.set_title("2 m moving turns" if col==0 else "Zero-radius pivots and direct transfers")
            if col==0: ax.set_ylabel(["Uniform | north (m)","Endpoint detail | north (m)","Uniform + orbit | north (m)"][r])
            if r==2: ax.set_xlabel("Local east (m)")
    fig.legend(handles=[Line2D([],[],color=c,label=l) for c,l in [
        ("#155571","Survey strip"),("#bf622d","Camera-off transfer"),("#047c59","Imaging orbit")]]+
        [Line2D([],[],ls="none",marker=".",color="#81314a",label="Stationary yaw")],
        loc="outside lower center",frameon=False,ncol=4)
    fig.savefig(out/"turns_before_after.png",dpi=185); plt.close(fig)


def report(out):
    previous=pd.read_csv(PRIOR/"comparison.csv")
    budget=read(DOCS/"results/case1_t2_headings/protocol.json")["time_budget_s"]
    native=read(out/"native/global_route.json")
    geom=[]; photos=[]
    for name in CASES+CONTROLS:
        m=out/name/"mission"
        prep=read(m/"preparation.json"); check_clock(m,prep)
        baseline="A" if name in CONTROLS else name
        old=previous[(previous.route==baseline)&(previous.trigger_phase==0)].iloc[0]
        if name=="A":
            assert np.isclose(prep["pivot_s"],native["stationary_yaw_estimated_s"])
            assert prep["pivot_count"]==native["stationary_yaw_count"]
        geom.append(dict(route=name,previous_h=old.mission_h,timed_h=prep["total_s"]/3600,
                         ideal_h=prep["ideal_s"]/3600,within_budget=prep["total_s"]<=budget,
                         previous_links_m=old.connection_m,link_saving_pct=100*(1-prep["connection_m"]/old.connection_m),
                         **{k:v for k,v in prep.items() if k not in ("sources","route","clock","sled_limits_deg")}))
        for clock in ("timed","ideal"):
            for phase in phases(name):
                folder=out/name/clock/f"phase_{int(100*phase):02d}"
                score=read(folder/"score.json")
                parent=previous[(previous.route==baseline)&(previous.trigger_phase==phase)].iloc[0]
                assert np.isclose(score["modeled_seconds"],prep["total_s" if clock=="timed" else "ideal_s"])
                assert score["phase"]==phase and score["ideal_pivots"]==(clock=="ideal")
                sensitivity={int(round(100*v["across_min"])):100*v["best_plan_fraction"] for v in score["overlap_sensitivity"]}
                photos.append(dict(route=name,clock=clock,phase=phase,prior_main60_pct=parent.mosaic60_pct,
                    main55_pct=sensitivity[55],main60_pct=100*score["best_plan_fraction"],main65_pct=sensitivity[65],
                    prior_core_local_pct=parent.core_in_best_local_pct,
                    core_local_pct=100*score["best_single_component_feature_fraction"],
                    bounded_pose_main_pct=100*score["bounded_plan_fraction"],pooled_pct=100*score["pooled_plan_fraction"]))
    g=pd.DataFrame(geom).set_index("route"); q=pd.DataFrame(photos)
    g.to_csv(out/"geometry.csv",float_format="%.6f"); q.to_csv(out/"camera.csv",index=False,float_format="%.6f")
    route_figure(out)
    base=DOCS/"results/case1_simplified_t1_global"
    with rasterio.open(base/"screen_grid.tif") as ds:
        box=ds.bounds
        shade=np.ma.masked_where(ds.read(2)==0,ds.read(1))
    extent=(0,box.right-box.left,0,box.top-box.bottom)
    fig,axes=plt.subplots(4,2,figsize=(11,12.5),layout="constrained",sharex=True,sharey=True)
    for ax,name in zip(axes.ravel(),CASES):
        with np.load(out/name/"mission/clock.npz") as clock:
            xy=clock["xy"]-[box.left,box.bottom]; kinds=clock["interval_kind"]
        segments=np.stack((xy[:-1],xy[1:]),axis=1)
        ax.imshow(shade,cmap="Greys",extent=extent,alpha=.45)
        for mask,color,width in [(np.isin(kinds,["transfer","return"]),"#bf622d",.65),
                                 (kinds=="survey","#155571",.75),(kinds=="orbit","#047c59",1.8)]:
            ax.add_collection(LineCollection(segments[mask],colors=color,linewidths=width))
        ax.scatter(*xy[0],marker="D",s=20,facecolor="white",edgecolor="black",zorder=5)
        ax.set(xlim=(-5,extent[1]+5),ylim=(-5,extent[3]+5),aspect="equal",
               title=f"{TITLES[name]} | {g.loc[name,'timed_h']:.2f} h")
    for ax in axes[-1]: ax.set_xlabel("Local east (m)")
    for ax in axes[:,0]: ax.set_ylabel("North (m)")
    fig.legend(handles=[Line2D([],[],color=c,label=l) for c,l in [
        ("#155571","Survey strips"),("#bf622d","Direct transfers"),("#047c59","Inward-looking orbit")]],
        loc="outside lower center",frameon=False,ncol=3)
    fig.suptitle("Simplified Case 1 | ROV stop-turn-go routes")
    fig.savefig(out/"all_pivot_routes.png",dpi=180); plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(12,5),sharey=True,layout="constrained")
    y=np.arange(len(CASES))
    for key,c,lab in [("previous_h","#75869a","Moving turns (prior)"),("timed_h","#126c58","Timed pivot"),("ideal_h","#b76c2d","Ideal pivot")]:
        axs[0].scatter(g.loc[list(CASES),key],y,label=lab,color=c,marker={"previous_h":"D","timed_h":"o","ideal_h":"|"}[key],s=45)
    axs[0].axvline(budget/3600,ls="--",color=".4",lw=1)
    axs[0].set(yticks=y,yticklabels=[TITLES[n] for n in CASES],xlabel="Mission time (h)",title="Gate to gate")
    axs[0].invert_yaxis()
    for ax,oldkey,key,title in zip(axs[1:],["mosaic60_pct","core_in_best_local_pct"],["main60_pct","core_local_pct"],["Whole AOI","Boulder core"]):
        for j,n in enumerate(CASES):
            for offset,vals,c,mark in [
                (-.16,previous[previous.route==n][oldkey],"#75869a","D"),
                (0,q[(q.route==n)&(q.clock=="timed")][key],"#126c58","o"),
                (.16,q[(q.route==n)&(q.clock=="ideal")][key],"#b76c2d","|")]:
                ax.plot([vals.min(),vals.max()],[j+offset]*2,color=c,lw=1.8)
                ax.scatter(vals.iloc[0],j+offset,color=c,marker=mark,s=24)
        ax.set(title=title,xlabel="Connected mosaic (%)")
    fig.legend(*axs[0].get_legend_handles_labels(),loc="outside lower center",ncol=3,frameon=False)
    fig.suptitle("Case 1: route time and connected coverage\nMarkers: nominal trigger phase; ranges: tested trigger offsets")
    fig.savefig(out/"product_comparison.png",dpi=185); plt.close(fig)
    print(g[["previous_h","timed_h","ideal_h","connection_m","pivot_count","margin_witness_m"]].round(2))


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    report(p.parse_args().out.resolve())
