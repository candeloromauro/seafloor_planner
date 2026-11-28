"""Compare full routes, local image components, sensitivity and clearance on fixed targets."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import rasterio

from replay_regional import CASES, RESULTS, PHASE_FOLDERS, mission_dir, phases

NAMES=dict(A="A. Uniform",B="B. Split, same bearing",C="C. Local fall line",D="D. Fall line + orbit",
           C_contour="C2. Local contours",D_contour="D2. Contours + orbit",O="O. Uniform + orbit",
           T="T. Uniform + tie strip")
DISPLAY=("A","B","C","D","O","T")


def read(path):
    return json.loads(path.read_text())


def report(out):
    src=RESULTS/"case1_simplified_t1_global"
    protocol=read(RESULTS/"case1_t2_headings/protocol.json")
    budget=protocol["time_budget_s"]
    seed,=pd.read_csv(src/"regions/knoll_candidates.csv").query("status=='selected'").to_dict("records")
    cells=pd.read_csv(src/"regions/knoll_cells.csv")
    cells=cells[(cells.id==seed["id"]) & (cells.layer=="core")]
    with rasterio.open(src/"screen_grid.tif") as ds:
        z,target,aff=ds.read(1),ds.read(2)>0,ds.transform
    with rasterio.open(src/"regions/planning_labels.tif") as ds:
        labels=ds.read(1)
    core=np.zeros_like(target); core[cells.row,cells.col]=True
    owner=labels==seed["owner"]
    cap=core & (z>=seed["base_m"]+.75*seed["height_m"])
    left=aff.c; bottom=aff.f+len(z)*aff.e
    extent=(0,z.shape[1]*aff.a,0,-z.shape[0]*aff.e)
    xc=(np.arange(z.shape[1])+.5)*aff.a
    yc=extent[3]+(np.arange(z.shape[0])+.5)*aff.e
    rows=[]; clearance=[]; cache={}; fixed_inputs=None
    background_ref=None
    for name in CASES:
        folder=out/name
        m=mission_dir(out,name)
        route=read(m/"route/global_route.json"); prep=read(m/"preparation.json")
        if name in ("B","C","D","C_contour","D_contour"):
            bg=[p for p in route["pieces"] if p["kind"]=="survey" and p["region"]==0]
            if background_ref is None: background_ref=bg
            if background_ref!=bg: raise ValueError("Changed regional background survey")
        if name in ("O","T"):
            a=read(mission_dir(out,"A")/"route/global_route.json")
            def strip_ends(r):
                return [(p["curve"]["start"],p["curve"]["end"]) for p in r["pieces"] if p["kind"]=="survey" and p["block"]!=-2]
            assert strip_ends(a)==strip_ends(route)
        with np.load(m/"clock.npz") as f:
            xy,s,t=f["xy"],f["s"],f["t"]
        with np.load(m/"clearance.npz") as f: state=f["state"]
        st=pd.read_csv(m/"stations.csv")
        vehicle_file,=[Path(k) for k in prep["sources"] if k.endswith("/vehicles/rov_lass.json")]
        vehicle=read(vehicle_file)
        yaw_axis=next(axis for axis in vehicle["axes"] if axis["axis"]=="yaw")
        yaw_min,yaw_max=yaw_axis["velocity_limits"]["value"]
        pitch_min,pitch_max=vehicle["mounting"]["joint"]["angle_limits_deg"]["value"]
        pitch=np.rad2deg(st.pitch_rad.to_numpy())
        yaw_rates=np.diff(np.rad2deg(np.unwrap(st.heading_rad)))/np.diff(t)
        weights=np.diff(s,prepend=s[0])/2+np.diff(s,append=s[-1])/2
        assert np.isclose(weights.sum(),route["complete_planar_length_m"],rtol=1e-5)
        assert np.isclose(t[-1],prep["complete_time_s"])
        col,row=~aff*(xy[:,0],xy[:,1])
        ix,iy=np.floor(col).astype(int),np.floor(row).astype(int)
        inside=(ix>=0)&(iy>=0)&(ix<z.shape[1])&(iy<z.shape[0])
        focus=np.zeros_like(inside); focus[inside]=owner[iy[inside],ix[inside]]
        imaging=np.isin(st.kind,["survey","orbit"])
        for zone,zm in [("boulder_region",focus),("elsewhere",~focus)]:
            for mode,km in [("imaging_pass",imaging),("connection",~imaging)]:
                clearance.append(dict(route=name,zone=zone,segment=mode,
                   **{k:weights[zm & km & (state==v)].sum() for v,k in
                      enumerate(["margin_witness_m","unknown_m","bounded_m","inconclusive_m"],1)}))
        for ph in phases(name):
            d=folder/PHASE_FOLDERS[ph]
            sc=read(d/"score.json")
            fprint={k:sc["inputs"][k]["sha256"] for k in
                    ("grid","mission","camera","payload","task","native","header","evaluator","optics","knolls","cells","labels")}
            if fixed_inputs is None: fixed_inputs=fprint
            if fprint!=fixed_inputs or not sc["spatial_cross_pass"] or sc["phase"]!=ph:
                raise ValueError("Non-comparable scoring configuration")
            with rasterio.open(d/"diagnostics.tif") as ds:
                reason=ds.read(ds.descriptions.index("reason")+1)
                bounded=ds.read(ds.descriptions.index("clearance_mosaic")+1)>0
            sub=sc["subdivision"]
            def up(mask): return mask.repeat(sub,0).repeat(sub,1)
            assert np.array_equal(up(target),reason>=0)
            best=reason==8; pooled=reason>=7
            assert np.isclose(best[up(target)].mean(),sc["best_plan_fraction"])
            assert sc["best_single_component_feature_fraction"]+1e-12>=best[up(core)].mean()
            thresholds={round(100*v["across_min"]):100*v["best_plan_fraction"] for v in sc["overlap_sensitivity"]}
            ranges=prep["station_m_by_clearance"]
            lengths=route["length_by_kind_m"]; survey=lengths["survey"]+lengths.get("orbit",0.)
            rows.append(dict(route=name,trigger_phase=ph,mission_h=t[-1]/3600,budget_slack_min=(budget-t[-1])/60,
                survey_m=survey,connection_m=route["complete_planar_length_m"]-survey,orbit_m=lengths.get("orbit",0.),
                mosaic55_pct=thresholds[55],mosaic60_pct=100*sc["best_plan_fraction"],mosaic65_pct=thresholds[65],
                pooled_pct=100*sc["pooled_plan_fraction"],bounded_poses_mosaic_pct=100*sc["bounded_plan_fraction"],
                core_in_global_pct=100*best[up(core)].mean(),core_in_best_local_pct=100*sc["best_single_component_feature_fraction"],
                core_pooled_pct=100*pooled[up(core)].mean(),core_flank_pooled_pct=100*pooled[up(core & ~cap)].mean(),
                core_cap_pooled_pct=100*pooled[up(cap)].mean(),owner_in_global_pct=100*best[up(owner)].mean(),
                largest_gap_m2=sc["largest_gap_plan_area_m2"],margin_witness_m=ranges["witness"],unknown_m=ranges["unknown"],
                inconclusive_m=ranges["inconclusive"],bare_contact_witness_m=prep["nominal_physical_contact_witness_m"],
                supported_first_hit_fail_count=prep["no_first_hit_among_constructed"],
                min_sled_pitch_deg=pitch.min(),max_sled_pitch_deg=pitch.max(),
                max_body_yaw_deg_s=np.max(abs(yaw_rates)),
                clock_above_profile_yaw_rate_s=np.diff(t)[(yaw_rates<yaw_min)|(yaw_rates>yaw_max)].sum(),
                below_or_above_profile_pitch_m=weights[(pitch<pitch_min-1e-8)|(pitch>pitch_max+1e-8)].sum(),
                unmodeled_height_clock_min=prep["estimated_time_with_unknown_height_s"]/60))
            if ph==0: cache[name]=(xy-[left,bottom],st,state,reason)
    df=pd.DataFrame(rows); df.to_csv(out/"comparison.csv",index=False,float_format="%.8f")
    pd.DataFrame(clearance).to_csv(out/"clearance_by_location.csv",index=False,float_format="%.4f")
    fig,axs=plt.subplots(len(DISPLAY),3,figsize=(12,2.4*len(DISPLAY)),layout="constrained")
    yy,xx=np.nonzero(owner)
    zoom=[xc[xx].min()-5,xc[xx].max()+5,yc[yy].min()-4,yc[yy].max()+4]
    for axes,name in zip(axs,DISPLAY):
        pos,st,state,reason=cache[name]
        vals=df[(df.route==name)&(df.trigger_phase==0)].iloc[0]
        pairs=np.stack((pos[:-1],pos[1:]),axis=1)
        for j,ax in enumerate(axes):
            if j<2:
                ax.imshow(np.ma.masked_where(~target,z),extent=extent,cmap="Greys",alpha=.45)
                for kind,color,width in [("connection","#88929a",.45),("survey","#175581",.8),("orbit","#b43c18",1.5)]:
                    k=st.kind.to_numpy()[:-1]
                    use=~np.isin(k,["survey","orbit"]) if kind=="connection" else k==kind
                    ax.add_collection(LineCollection(pairs[use],colors=color,linewidths=width))
                if j==1:
                    at=np.flatnonzero(st.kind=="orbit")[::60]
                    ax.quiver(*pos[at].T,np.cos(st.heading_rad.to_numpy()[at]),np.sin(st.heading_rad.to_numpy()[at]),
                              color="#a42d11",angles="xy",scale_units="xy",scale=.37,width=.006)
            else:
                mask=np.where(reason==8,2,np.where(reason==7,1,0))
                ax.imshow(np.ma.masked_where(reason<0,mask),extent=extent,vmin=0,vmax=2,interpolation="nearest",
                          cmap=ListedColormap(["#e4ded9","#a2b9c7","#087962"]))
            ax.contour(xc,yc,owner.astype(float),levels=[.5],colors="#844e90",linewidths=.65)
            ax.set_aspect("equal")
            if j==1: ax.axis(zoom)
            else: ax.set(xlim=(-7,extent[1]+7),ylim=(-7,extent[3]+7))
            ax.tick_params(labelsize=7)
        axes[0].set_ylabel(NAMES[name]+"\nNorth (m)",fontsize=9)
        axes[2].set_title(f"{vals.mosaic60_pct:.1f}% of AOI; {vals.mission_h:.2f} h",fontsize=9)
    axs[0,0].set_title("Complete route"); axs[0,1].set_title("Boulder region (detail)")
    for ax in axs[-1]: ax.set_xlabel("Local east (m)")
    handles=[Line2D([],[],color=c,lw=3,label=l) for c,l in [
        ("#175581","Survey strips"),("#88929a","Camera off"),("#b43c18","Orbit / inward yaw"),
        ("#844e90","Boulder region"),("#087962","One connected mosaic"),("#a2b9c7","Multiple views only")]]
    fig.legend(handles=handles,loc="outside lower center",ncol=3,frameon=False)
    fig.suptitle("Simplified Case 1: complete ROV routes and modeled photographic mosaic")
    fig.savefig(out/"routes_and_mosaics.png",dpi=180); plt.close(fig)
    main=df[df.trigger_phase==0].set_index("route").loc[list(CASES)]
    fig,axs=plt.subplots(1,3,figsize=(12,4.5),layout="constrained",sharey=True)
    y=np.arange(len(main))
    for col,mark,c,label in [("core_pooled_pct","o","#738693","Two usable views"),("core_in_best_local_pct","s","#c46621","One local mosaic"),
                            ("core_in_global_pct","D","#147966","Part of main mosaic")]:
        axs[0].scatter(main[col],y,marker=mark,color=c,label=label)
    axs[0].set(title="Boulder coverage",xlabel="% of core",xlim=(-3,103),yticks=y,yticklabels=[NAMES[n] for n in main.index])
    axs[0].invert_yaxis(); axs[0].legend(loc="upper center",bbox_to_anchor=(.5,-.15),frameon=False,fontsize=8)
    axs[1].barh(y,main.mission_h,color="#426580"); axs[1].axvline(budget/3600,color="#a33c2c",ls="--")
    axs[1].set(title="Full mission time",xlabel="hours (dashed: budget)")
    axs[2].barh(y,main.margin_witness_m,color="#a84e39"); axs[2].set(title="Witnessed hull-margin violations",xlabel="sample-weighted route metres")
    fig.savefig(out/"feature_time_clearance.png",dpi=180); plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(10.8,3.6),layout="constrained")
    for variant,color,marker in [("A","#364c73","o"),("O","#b25125","s"),("T","#087962","^")]:
        sample=df[df.route==variant].sort_values("trigger_phase")
        for ax,field in zip(axs,["mosaic60_pct","core_in_best_local_pct","mosaic65_pct"]):
            ax.plot(sample.trigger_phase,sample[field],color=color,marker=marker,label=NAMES[variant],
                    ls="--" if variant=="O" else "-",alpha=.85)
    for ax,title in zip(axs,["AOI mosaic | 60% overlap","Local boulder mosaic | 60%","AOI mosaic | 65% overlap"]):
        ax.set(title=title,xlabel="Trigger phase (frame intervals)",xticks=[0,.25,.5,.75])
        ax.set_ylim(bottom=0); ax.grid(axis="y",alpha=.25)
    axs[0].set_ylabel("Connected coverage (%)")
    fig.legend(*axs[0].get_legend_handles_labels(),loc="outside lower center",ncol=3,frameon=False)
    fig.savefig(out/"phase_sensitivity.png",dpi=180); plt.close(fig)
    print(main[["mission_h","mosaic60_pct","core_in_global_pct","core_in_best_local_pct","core_pooled_pct","margin_witness_m"]].round(2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    report(p.parse_args().out.resolve())
