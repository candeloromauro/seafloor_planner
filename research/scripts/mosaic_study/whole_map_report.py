"""Plot complete routes on a common measured DEM and summarize held-out scores."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import rasterio
from shapely.geometry import shape

from original_case1 import target
from regional_case1 import mask_polygon
from whole_map_study import SURFACE, mission, read


def geometry(folder):
    p=read(folder/"preparation.json")
    route=read(folder/"route/global_route.json")
    gate=np.array([route["configuration"][key] for key in ("gate_east_m","gate_north_m")])
    xy=gate;survey=[];transit=[]
    for piece in route["pieces"]:
        assert piece["curve"]["type"]=="straight"
        v=np.array([piece["curve"]["start"],piece["curve"]["end"]])
        np.testing.assert_allclose(v[0],xy,rtol=0,atol=1e-7)
        (survey if piece["kind"]=="survey" else transit).append(v);xy=v[1]
    np.testing.assert_allclose(xy,gate,rtol=0,atol=1e-7)
    for pieces,key in [(survey,"survey_m"),(transit,"connection_m")]:
        assert abs(np.linalg.norm(np.diff(pieces,axis=1),axis=-1).sum()-p[key])<1e-5
    return p,gate,np.array(survey),np.array(transit),target(route)


def layout(root,names,titles):
    with rasterio.open(SURFACE/"screen_grid.tif") as ds:
        target_mask=ds.read(2)>0;z=np.where(target_mask,ds.read(1),np.nan)
        x0,y0=ds.bounds.left,ds.bounds.bottom;w=ds.bounds.right-x0;h=ds.bounds.top-y0
    origin=np.array([x0,y0])
    with rasterio.open(SURFACE/"regions/planning_labels.tif") as ds:
        ids=ds.read(1)
        regions=[mask_polygon(ids==i,ds.transform) for i in np.unique(ids) if i>0]
    fig,axs=plt.subplots(1,len(names),figsize=(6.5*len(names),4.7),sharex=True,sharey=True,layout="constrained")
    for ax,name,title in zip(axs,names,titles):
        p,gate,survey,links,area=geometry(mission(root,name))
        ax.imshow(z,extent=(0,w,0,h),cmap="Greys",interpolation="nearest",alpha=.29)
        for region in regions:
            for poly in (region.geoms if region.geom_type=="MultiPolygon" else [region]):
                for ring in [poly.exterior,*poly.interiors]:
                    ax.plot(*(np.array(ring.coords)-origin).T,color="#55585b",lw=.55,alpha=.77)
        ax.plot(*(np.array(area.exterior.coords)-origin).T,color="#393b3b",lw=.95)
        d=survey[:,1]-survey[:,0]
        b=np.rad2deg(np.arctan2(d[:,0],d[:,1]))%180
        global_bearing=read(root/"selection.json")["uniform_bearing"]
        changed=np.abs((b-global_bearing+90)%180-90)>1e-4
        ax.add_collection(LineCollection(links-origin,colors="#68557b",linestyles="dashed",linewidths=.7,alpha=.80))
        for mask,color,thickness in [(~changed,"#156a7b",.83),(changed,"#c24b12",1.35)]:
            ax.add_collection(LineCollection(survey[mask]-origin,colors=color,linewidths=thickness))
        ax.scatter(*(gate-origin),marker="*",s=115,color="#252424",edgecolor="white",linewidth=.7,zorder=5)
        ax.set(aspect="equal",xlim=(-3,w+3),ylim=(-3,h+3),xlabel="Local east (m)",title=title)
        ax.text(.99,.014,f'{len(survey)} survey passes  |  {p["total_s"]/3600:.2f} h',
                transform=ax.transAxes,ha="right",fontsize=9,bbox=dict(facecolor="white",edgecolor="none",alpha=.85))
    axs[0].set_ylabel("Local north (m)")
    handles=[Line2D([],[],color=c,ls=ls,marker=mk,label=t) for t,c,ls,mk in [
        ("Global bearing","#156a7b","-",""),("Changed bearing","#c24b12","-",""),
        ("Camera-off connection","#68557b","--",""),("Region boundary","#55585b","-",""),
        ("Start / finish","#252424","None","*")]]
    fig.legend(handles=handles,loc="outside lower center",ncols=5,frameon=False)
    return fig


def report(root,cfg):
    selection=read(root/"selection.json"); winner=selection["uniform"]
    selected=[winner,"regional",*cfg["design_sensitivity"],"split_control"]
    rows=[]; reference=None
    for name in selected+[f"global_{b:03d}" for b in cfg["bearings_deg"] if f"global_{b:03d}" not in selected]:
        alias=root/name/"alias.json"; actual=read(alias)["same_as"] if alias.exists() else name
        folder=mission(root,actual); prep,_,survey,_,_=geometry(folder)
        design=read(root/name/"design.json") if (root/name/"design.json").exists() else {}
        for phase in ([cfg["design_phase"],*cfg["holdout_phases"]] if name in selected else [cfg["design_phase"]]):
            s=read(root/actual/f"phase_{int(phase*100):02d}"/"score.json")
            shared=[s["inputs"][k]["sha256"] for k in ("grid","camera","payload","mission","task","optics","native")]
            if reference is None:reference=shared
            assert shared==reference and np.isclose(prep["total_s"],s["modeled_seconds"]) and s["phase"]==phase
            rows.append(dict(route=name,resolved_route=actual,phase=phase,design=phase==cfg["design_phase"],
                       changed_area_pct=design.get("changed_area_pct",0),survey_passes=len(survey),
                       hours=prep["total_s"]/3600,budget_pass=prep["total_s"]/3600<=cfg["mission_budget_h"],
                       survey_m=prep["survey_m"],connection_m=prep["connection_m"],pivots=prep["pivot_count"],
                       margin_violation_m=prep["margin_witness_m"],contact_m=prep["bare_contact_witness_m"],
                       unknown_clearance_m=prep["unknown_m"],stationary_margin_s=prep["pivot_margin_witness_s"],
                       stationary_unknown_s=prep["pivot_unknown_s"],
                       mosaic_pct=100*s["best_plan_fraction"],bounded_mosaic_pct=100*s["bounded_plan_fraction"],
                       repeated_views_pct=100*s["pooled_plan_fraction"],gap_m2=s["largest_gap_plan_area_m2"],
                       boulder_mosaic_pct=100*s["best_single_component_feature_fraction"]))
    data=pd.DataFrame(rows);data.to_csv(root/"scores.csv",index=False,float_format="%.6f")
    for variant,title,file in [
        ("regional_light","Regional headings: four changed regions","routes_within_budget.png"),
        ("regional_local","Regional headings: local choices without boundary cost","routes_all_local.png")]:
        fig=layout(root,[winner,variant],["Uniform: selected global heading",title])
        fig.savefig(root/file,dpi=210);plt.close(fig)
    # Same held-out half-frame offset for both routes. The largest component
    # can change location when frames are excluded; use separate maps, not an overlay.
    fig,axs=plt.subplots(2,2,figsize=(10,6.8),layout="constrained",sharex=True,sharey=True)
    for col,(name,title) in enumerate([(winner,"Uniform"),("regional_light","Four regions redirected")]):
        with rasterio.open(root/name/"phase_50/diagnostics.tif") as ds:
            w,h=ds.bounds.right-ds.bounds.left,ds.bounds.top-ds.bounds.bottom
            for row,(band,label) in enumerate([("best_mosaic","Nominal poses"),("clearance_mosaic","Clearance-bounded poses")]):
                z=ds.read(ds.descriptions.index(band)+1);den=(z>=0).sum()
                axs[row,col].imshow(np.ma.masked_less(z,0),extent=(0,w,0,h),interpolation="nearest",
                     cmap=ListedColormap(["#e3e4df","#086d72"]),vmin=0,vmax=1)
                axs[row,col].set_title(f"{title}: {100*(z>0).sum()/den:.1f}%")
                if col==0:axs[row,col].set_ylabel(label+"\nLocal north (m)")
                if row==1:axs[row,col].set_xlabel("Local east (m)")
    fig.suptitle("Area in the largest connected mosaic at the same trigger offset")
    fig.savefig(root/"connected_mosaics.png",dpi=190);plt.close(fig)
