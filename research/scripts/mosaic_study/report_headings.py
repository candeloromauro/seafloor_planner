"""Audit the six Case 1 routes and compare the best connected mosaic, not pooled views."""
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
from matplotlib.collections import LineCollection

from sweep_headings import RESULTS


def read(path):
    return json.loads(path.read_text())


def boulder_mask(shape, sub):
    directory=RESULTS/"case1_simplified_t1_global/regions"
    seeds=pd.read_csv(directory/"knoll_candidates.csv")
    cells=pd.read_csv(directory/"knoll_cells.csv")
    cells=cells[(cells.layer=="core") & cells.id.isin(seeds.loc[seeds.status=="selected","id"])]
    mask=np.zeros(tuple(n//sub for n in shape),bool)
    mask[cells.row,cells.col]=True
    return mask.repeat(sub,0).repeat(sub,1)


def clearance_figure(root,folders):
    fig,axes=plt.subplots(1,2,figsize=(10,3.9),layout="constrained",sharex=True,sharey=True)
    palette={1:"#b42032",2:"#a9a7a5",3:"#1a6f63",4:"#dc9e31"}
    for ax,(bearing,folder) in zip(axes,folders,strict=True):
        with np.load(folder/"mission/clock.npz") as data: xy=data["xy"]
        with np.load(folder/"mission/clearance.npz") as data: states=data["state"]
        with rasterio.open(folder/"diagnostics.tif") as ds:
            xy=xy-np.array([ds.bounds.left,ds.bounds.bottom])
        segments=np.stack((xy[:-1],xy[1:]),axis=1)
        for value in (2,4,3,1):
            visible=states[:-1]==value
            ax.add_collection(LineCollection(segments[visible],colors=palette[value],
                                            linewidths=1.15 if value==1 else .6))
        ax.autoscale(); ax.set_aspect("equal"); ax.set_xlabel("Local east (m)")
        ax.set_title(f"{bearing}° survey-line bearing")
    axes[0].set_ylabel("Local north (m)")
    fig.suptitle("Whole-route clearance screen at sampled stations")
    fig.legend(handles=[Patch(color=palette[k],label=v) for k,v in
                        [(1,"Margin violation"),(2,"Unknown"),(3,"Positive bounded evidence"),(4,"Inconclusive")]],
               loc="outside lower center",ncol=4,frameon=False)
    fig.savefig(root/"clearance_routes.png",dpi=180); plt.close(fig)


def report(root):
    protocol=read(root/"protocol.json")
    ref=Path(protocol["reference"]); reference=read(ref/"score.json")
    ref_route=read(ref/"mission/route/global_route.json")
    rows=[]; targets=None; core=None
    fig,axes=plt.subplots(2,3,figsize=(13,6.7),layout="constrained",sharex=True,sharey=True)
    colors=["#e7e5e1","#a4b7c9","#08785e"]
    for bearing,ax in zip(protocol["bearings_cw_grid_north_deg"],axes.flat,strict=True):
        folder=ref if bearing==150 else root/f"bearing_{bearing:03d}"
        if not (folder/"score.json").exists():
            rows.append(dict(bearing_deg=bearing,status="not scored"))
            ax.text(.5,.5,"Not scored",ha="center",transform=ax.transAxes)
            ax.set_title(f"{bearing}°")
            continue
        score=read(folder/"score.json"); prep=read(folder/"mission/preparation.json")
        route=read(folder/"mission/route/global_route.json")
        config=dict(route["configuration"])
        angle=config.pop("survey_heading_ccw_from_east_deg")
        if (90-angle)%180!=bearing or config!={k:v for k,v in ref_route["configuration"].items()
                                               if k!="survey_heading_ccw_from_east_deg"}:
            raise ValueError(f"Route settings differ beyond survey heading: {bearing}")
        for key in ("camera","payload","task","grid","mission","native","header","optics","evaluator"):
            if score["inputs"][key]["sha256"]!=reference["inputs"][key]["sha256"]:
                raise ValueError(f"Non-comparable {key} for {bearing}")
        if score["phase"]!=protocol["phase"] or score["subdivision"]!=protocol["subdivision"]:
            raise ValueError("Inconsistent reference phase or quadrature")
        with rasterio.open(folder/"diagnostics.tif") as ds:
            reason=ds.read(ds.descriptions.index("reason")+1)
            bounded=ds.read(ds.descriptions.index("clearance_mosaic")+1)==1
            extent=[0,ds.width*ds.transform.a,0,-ds.height*ds.transform.e]
            step=ds.transform.a
        mask=reason>=0
        if targets is None:
            targets=mask; core=boulder_mask(mask.shape,score["subdivision"]) & mask
        np.testing.assert_array_equal(mask,targets)
        np.testing.assert_allclose([np.mean(reason[mask]==8),np.mean(bounded[mask]),mask.sum()*step**2],
                                   [score["best_plan_fraction"],score["bounded_plan_fraction"],
                                    reference["target_plan_area_m2"]],rtol=1e-10)
        check=route["planar_checks"]
        if (max(check[k] for k in ("gate_position_error_m","gate_heading_error_deg","max_join_gap_m",
                                   "max_join_heading_error_deg","outside_permitted_transit_length_m",
                                   "survey_length_outside_owner_m"))>1e-4 or
                check["minimum_horizontal_radius_m"]<config["min_turn_radius_m"]-1e-5):
            raise ValueError(f"Failed planar validation: {bearing}")
        state=prep["station_m_by_clearance"]
        np.testing.assert_allclose(sum(state.values()),route["complete_planar_length_m"],rtol=1e-5)
        thresholds={round(100*d["across_min"]):100*d["best_plan_fraction"]
                    for d in score["overlap_sensitivity"]}
        t=score["modeled_seconds"]
        np.testing.assert_allclose(t,prep["complete_time_s"],atol=1e-7,rtol=0)
        row=dict(bearing_deg=bearing,status="scored",native_axis_deg=angle,strips=route["survey_strip_count"],
                 time_h=t/3600,within_budget=t<=protocol["time_budget_s"]+1e-6,
                 budget_margin_min=(protocol["time_budget_s"]-t)/60,
                 horizontal_length_m=route["complete_planar_length_m"],
                 camera_off_links_m=route["complete_planar_length_m"]-route["length_by_kind_m"]["survey"],
                 mosaic55_pct=thresholds[55],mosaic60_pct=100*score["best_plan_fraction"],mosaic65_pct=thresholds[65],
                 bounded_mosaic60_pct=100*score["bounded_plan_fraction"],pooled60_pct=100*score["pooled_plan_fraction"],
                 boulder_in_best_pct=100*np.mean(reason[core]==8),boulder_pooled_pct=100*np.mean(reason[core]>=7),
                 largest_gap_m2=score["largest_gap_plan_area_m2"],positive_clearance_m=state["bounded"],
                 nominal_margin_violation_m=state["witness"],unknown_clearance_m=state["unknown"],
                 inconclusive_clearance_m=state["inconclusive"],bare_contact_witness_m=prep["nominal_physical_contact_witness_m"],
                 hull_screen="violation" if state["witness"] else "unresolved" if state["unknown"]+state["inconclusive"] else "bounded at stations")
        rows.append(row)
        display=np.where(reason==8,2,np.where(reason==7,1,0))
        ax.imshow(np.ma.masked_where(~mask,display),extent=extent,cmap=ListedColormap(colors),
                  interpolation="nearest",vmin=-.5,vmax=2.5)
        ax.contour((np.arange(mask.shape[1])+.5)*step,extent[3]-(np.arange(mask.shape[0])+.5)*step,
                   core,levels=[.5],colors=["#422939"],linewidths=.7)
        suffix=" (reference)" if bearing==150 else ""
        ax.set_title(f"{bearing}°{suffix}   |   {row['mosaic60_pct']:.1f}%   |   {row['time_h']:.2f} h",fontsize=12)
    for ax in axes[:,0]: ax.set_ylabel("Local north (m)")
    for ax in axes[-1]: ax.set_xlabel("Local east (m)")
    fig.suptitle("One connected photographic mosaic by survey-line bearing (60% cross-strip overlap)")
    fig.legend(handles=[Patch(facecolor=c,label=t) for c,t in zip(colors,
               ["Other / unknown","Multiple usable views only","Largest connected mosaic"])]+
               [Patch(facecolor="none",edgecolor="#422939",label="Boulder core")],
               loc="outside lower center",ncol=4,frameon=False)
    fig.savefig(root/"mosaics.png",dpi=180); plt.close(fig)
    frame=pd.DataFrame(rows)
    frame.to_csv(root/"comparison.csv",index=False)
    tested=frame[frame.status=="scored"]
    eligible=tested[tested.within_budget==True]
    ranks=[]
    for threshold in (55,60,65):
        col=f"mosaic{threshold}_pct"
        for rank,(_,r) in enumerate(eligible.sort_values([col,"time_h"],ascending=[False,True]).iterrows(),1):
            ranks.append(dict(across_overlap_pct=threshold,budget_rank=rank,bearing_deg=r.bearing_deg,
                              one_mosaic_pct=r[col],hull_screen=r.hull_screen))
    pd.DataFrame(ranks).to_csv(root/"sensitivity_ranks.csv",index=False)
    if not eligible.empty:
        winner=int(eligible.sort_values(["mosaic60_pct","time_h"],ascending=[False,True]).iloc[0].bearing_deg)
        if winner!=150:
            clearance_figure(root,[(150,ref),(winner,root/f"bearing_{winner:03d}")])
    print(frame[["bearing_deg","status","time_h","within_budget","mosaic55_pct","mosaic60_pct","mosaic65_pct",
                 "bounded_mosaic60_pct","boulder_in_best_pct","nominal_margin_violation_m","unknown_clearance_m"]].to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=RESULTS/"case1_t2_headings")
    report(p.parse_args().out)
