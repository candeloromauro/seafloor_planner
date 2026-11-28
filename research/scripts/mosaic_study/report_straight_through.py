"""Check the timed camera gates and compare straight-through candidates with the frozen controls."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
import rasterio
from shapely.geometry import shape

from straight_through import BASE, DEST
from whole_map_study import OUT, SURFACE, mission, read


def inventory(route):
    return sorted((p["region"],*sorted([tuple(p["curve"]["start"]),tuple(p["curve"]["end"])]))
                  for p in route["pieces"] if p["kind"]=="survey")


def validate(folder,base,reserve):
    route=read(folder/"route/global_route.json");prep=read(folder/"preparation.json")
    assert inventory(route)==inventory(base)
    assert route["configuration"]==base["configuration"]
    c=route["configuration"];gate=[c["gate_east_m"],c["gate_north_m"]]
    with np.load(folder/"clock.npz") as clock:
        xy=clock["xy"];k=clock["interval_kind"];ids=clock["acquisition_leg"];s=clock["s"]
        np.testing.assert_allclose(xy[[0,-1]],[gate,gate],rtol=0,atol=1e-7)
        assert np.all(np.diff(clock["t"])>0)
        assert np.all((ids>=0)==(k=="survey"))
        length=np.diff(s);np.testing.assert_allclose(length[ids>=0].sum(),prep["survey_m"])
        through=np.flatnonzero(k=="through")
        batches=np.split(through,np.flatnonzero(np.diff(through)!=1)+1)
        assert len(batches)==len(prep["crossings"])
        for intervals,check in zip(batches,prep["crossings"]):
            i,j=intervals[[0,-1]]
            assert k[i-1]==k[j+1]=="survey" and ids[i-1]!=ids[j+1]
            assert (length[i-1:j+2]>0).all()
            assert check["passed"] and check["min_known_slack_m"]>reserve
            np.testing.assert_allclose(xy[[i,j+1]],[check["start"],check["end"]],rtol=0,atol=1e-7)


def figure(root,folder):
    with rasterio.open(SURFACE/"screen_grid.tif") as ds:
        z=np.where(ds.read(2)>0,ds.read(1),np.nan);x,y=ds.bounds.left,ds.bounds.bottom
        extent=(0,ds.bounds.right-x,0,ds.bounds.top-y)
    origin=np.array([x,y])
    zones=read(OUT/"regional_light/zones.json")["zones"]
    fig,axs=plt.subplots(1,3,figsize=(14,4.3),layout="constrained")
    checks=read(folder/"preparation.json")["crossings"]
    largest=max(checks,key=lambda g:g["length_m"])
    center=(np.array(largest["start"])+largest["end"])/2-origin
    for ax,route,title in zip(axs,[BASE,folder,folder],["Four-region reference","With straight-through connections","Detail at longest crossing"]):
        ax.imshow(z,extent=extent,cmap="Greys",alpha=.25,interpolation="nearest")
        for region in zones:
            poly=shape(region["geometry"])
            for ring in [poly.exterior,*poly.interiors]:
                ax.plot(*(np.asarray(ring.coords)-origin).T,color=".45",lw=.7)
        data=read(route/"route/global_route.json");kinds={}
        for p in data["pieces"]:
            v=np.array([p["curve"]["start"],p["curve"]["end"]])-origin
            kinds.setdefault(p["kind"],[]).append(v)
        for k,col,lw,style in [("transfer","#9c94a2",.7,"dashed"),("return","#9c94a2",.7,"dashed"),
                   ("survey","#276f82",.8,"solid"),("through","#d34613",3.5,"solid")]:
            ax.add_collection(LineCollection(kinds.get(k,[]),colors=col,linewidths=lw,linestyles=style))
        ax.set(title=title,xlabel="Local east (m)",aspect="equal")
        ax.set_xlim(extent[:2]);ax.set_ylim(extent[2:])
    x,y=center;axs[1].add_patch(Rectangle((x-10,y-6),20,12,fill=False,ec="#242424",lw=1))
    axs[2].set_xlim(x-10,x+10);axs[2].set_ylim(y-6,y+6)
    axs[0].set_ylabel("Local north (m)")
    fig.legend(handles=[Line2D([],[],color=c,ls=ls,lw=lw,label=t) for t,c,ls,lw in [
       ("Survey (camera on)","#276f82","-",1.3),("Ordinary transit","#9c94a2","--",1),
       ("Straight through (camera off)","#d34613","-",3),("Zone boundary",".45","-",1)]],
       loc="outside lower center",ncols=4,frameon=False)
    fig.savefig(root/"straight_through_routes.png",dpi=210);plt.close(fig)


def report(root):
    base=read(BASE/"route/global_route.json")
    candidates=[(n,mission(OUT,n),OUT/n) for n in ("global_090_prior","split_control","regional_light")]
    for name,study,reserve in [("bridge",root,0.),("bridge_10cm",root/"reserve_10cm",.1)]:
        decision=read(study/"decision.json");sel=decision["selected"]
        if sel=="unchanged_regional_light":
            candidates.append((name,BASE,OUT/"regional_light"));continue
        folder=mission(study,sel);validate(folder,base,reserve)
        if name=="bridge":figure(root,folder)
        candidates.append((name,folder,study/sel))
    rows=[];common=None
    for name,m,phas in candidates:
        prep=read(m/"preparation.json");checks=prep.get("crossings",[])
        for phase in (0,25,50,75):
            s=read(phas/f"phase_{phase:02d}"/"score.json")
            hashes=[s["inputs"][k]["sha256"] for k in ("grid","mission","camera","payload","task","native","optics")]
            if common is None:common=hashes
            assert hashes==common and s["spatial_cross_pass"] and not s["ideal_pivots"]
            assert s["phase"]==phase/100 and abs(s["modeled_seconds"]-prep["total_s"])<1e-5
            rows.append(dict(route=name,phase=phase/100,mission_h=prep["total_s"]/3600,
                survey_m=prep["survey_m"],camera_off_m=prep["connection_m"],pivots=prep["pivot_count"],
                crossing_count=len(checks),crossing_m=sum(r["length_m"] for r in checks),
                margin_violation_m=prep["margin_witness_m"],contact_m=prep["bare_contact_witness_m"],
                unknown_m=prep["unknown_m"],pivot_margin_s=prep["pivot_margin_witness_s"],
                mosaic_pct=100*s["best_plan_fraction"],bounded_mosaic_pct=100*s["bounded_plan_fraction"],
                pooled_pct=100*s["pooled_plan_fraction"],local_boulder_mosaic_pct=100*s["best_single_component_feature_fraction"]))
    pd.DataFrame(rows).to_csv(root/"comparison.csv",index=False,float_format="%.6f")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,default=DEST)
    report(p.parse_args().out)
