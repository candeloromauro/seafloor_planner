"""Audit the native T1 hit-bin outputs; never interpret a hit as full cell coverage."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import rasterio
from scipy import ndimage as ndi

GATES = ["major footprint", "minor footprint", "along spacing", "across spacing", "minimum range", "maximum range"]
METRICS = ["score","major_m","minor_m","along_m","across_m","incidence_deg","range_m"]
UNKNOWN, FAIL, PASS = 1, 2, 3
NEIGHBORS = np.ones((3,3), bool)


def verify_reference(folder, native, target):
    with np.load(folder/"reference_cell_screen.npz") as reference:
        np.testing.assert_array_equal(reference["target"], target)
        np.testing.assert_array_equal(native.seen, reference["seen"][target])
        native_values = native[METRICS].to_numpy()
        ref = reference["best"][target]
        ok = np.isfinite(ref[:,0])
        np.testing.assert_array_equal(np.isfinite(native_values[:,0]),ok)
        np.testing.assert_array_equal(native_values[:,0]<=1,ref[:,0]<=1)
        np.testing.assert_allclose(native_values[ok],ref[ok],rtol=1e-8,atol=1e-8)
        np.testing.assert_allclose(native.survey_score,reference["survey_best"][target,0],rtol=1e-8,atol=1e-8)
    return dict(target_bins=int(target.sum()), differing_seen_scored_or_pass_bins=0,
                max_abs_joint_score_difference=float(np.abs(native_values[ok,0]-ref[ok,0]).max()),
                agreement_scope="same prepared terrain support and pose stations; independent acoustic implementations")


def summary(mask, status):
    n=int(mask.sum())
    counts=[int((mask & (status==k)).sum()) for k in (PASS,FAIL,UNKNOWN)]
    assert n==sum(counts)
    return dict(cells=n,passing=counts[0],failing=counts[1],unknown=counts[2],
                pass_pct=100*counts[0]/n if n else None)


def components(mask, fail, unknown, edge, core, reason, gain, affine, family):
    """8-neighbor case convention; area of horizontal bin proxies, not surface area."""
    labels,n=ndi.label(mask,structure=NEIGHBORS)
    rows=[]
    for label,window in enumerate(ndi.find_objects(labels),1):
        i,j=np.nonzero(labels[window]==label)
        i+=window[0].start; j+=window[1].start
        x=affine.c+(j+.5)*affine.a;y=affine.f+(i+.5)*affine.e
        codes=reason[i,j]; codes=codes[codes>0]
        rows.append(dict(family=family,cells=len(i),planar_bin_area_m2=len(i)*abs(affine.a*affine.e),
            failing=int(fail[i,j].sum()),unknown=int(unknown[i,j].sum()),boulder_core_cells=int(core[i,j].sum()),
            rescued_by_slower_speed=int(gain[i,j].sum()),
            touches_target_edge=bool(edge[i,j].any()),east_centroid_m=x.mean(),north_centroid_m=y.mean(),
            west_m=x.min()-affine.a/2,east_m=x.max()+affine.a/2,south_m=y.min()+affine.e/2,north_m=y.max()-affine.e/2,
            most_frequent_limiting_gate=GATES[np.bincount(codes).argmax()-1] if len(codes) else "unassessed"))
    rows.sort(key=lambda r:(-r["cells"],r["north_centroid_m"],r["east_centroid_m"]))
    for k,row in enumerate(rows,1): row["rank"]=k
    return rows


def plot(out,z,a,target,core,status,reason,persistent,stations,step):
    colors=["#d9dce1","#cb4f46","#529d85"]
    gate_colors=["#a44232","#ee9d3e","#465ca2","#30a0a0","#8d4999","#3d4954"]
    extent=np.array((a.c,a.c+a.a*z.shape[1],a.f+a.e*z.shape[0],a.f))
    origin=np.array([extent[0],extent[2]])
    extent-=np.repeat(origin,2)
    xs=(np.arange(z.shape[1])+.5)*a.a
    ys=(np.arange(z.shape[0])+.5)*a.e+extent[3]
    fig,axes=plt.subplots(2,2,figsize=(13,8.7),layout="constrained")
    def image(ax,data,**kw):
        return ax.imshow(data,extent=extent,origin="upper",interpolation="nearest",**kw)
    def outline(ax):
        if np.any(core): ax.contour(xs,ys,core,levels=[.5],colors="#20242a",linewidths=.8)
    ax=axes[0,0]
    im=image(ax,np.where(target,z,np.nan),cmap="cividis")
    ax.plot(stations.east_m-origin[0],stations.north_m-origin[1],lw=.45,color="white",alpha=.78)
    # Exterior turns are part of the cost even where the DEM cannot support a pose.
    ax.set_facecolor("#778089")
    ax.scatter(stations.east_m.iloc[0]-origin[0],stations.north_m.iloc[0]-origin[1],marker="D",s=20,c="#c64243",edgecolors="white")
    outline(ax);fig.colorbar(im,ax=ax,shrink=.75,label="Elevation [m]")
    ax.set_title("A. Frozen route on the simplified boulder")
    ax=axes[0,1]; image(ax,np.ma.masked_where(~target,status),cmap=ListedColormap(colors),vmin=.5,vmax=3.5)
    outline(ax);ax.set_title("B. Best joint observation in each 0.5 m bin")
    ax.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,["Unknown","Fails","Passes"])],
              loc="lower left",fontsize=8)
    ax=axes[1,0];image(ax,np.ma.masked_where(~target,np.zeros(z.shape)),cmap=ListedColormap(["#e9edef"]))
    image(ax,np.ma.masked_where(reason==0,reason),cmap=ListedColormap(gate_colors),vmin=.5,vmax=6.5)
    outline(ax);ax.set_title("C. Limiting gate of the best failing observation")
    ax.legend(handles=[Patch(color=c,label=l) for i,(c,l) in enumerate(zip(gate_colors,GATES),1) if (reason==i).any()],
              loc="lower left",fontsize=8,ncol=2)
    ax=axes[1,1];image(ax,np.ma.masked_where(~target,status),cmap=ListedColormap(colors),vmin=.5,vmax=3.5)
    outline(ax)
    i,j=np.where(persistent&core)
    if len(i): ax.scatter(xs[j],ys[i],s=3,c="#49212b",marker=".",linewidths=0)
    i,j=np.where(core)
    if len(i):
        pad=6;ax.set_xlim(xs[j].min()-pad,xs[j].max()+pad);ax.set_ylim(ys[i].min()-pad,ys[i].max()+pad)
    ax.set_title("D. Boulder detail: failures at both finer steps")
    ax.legend(handles=[Line2D([],[],color="#20242a",lw=1,label="Detected core"),
                       Line2D([],[],ls="",marker=".",color="#49212b",label="Persistent failure in core")],
              loc="lower left",fontsize=8)
    for ax in axes.ravel(): ax.set(xlabel="Local east [m]",ylabel="Local north [m]",aspect="equal")
    fig.suptitle(f"Case 1 | ROV–LASS multibeam geometry at {step:g} m route stations",fontsize=16)
    fig.savefig(out/"diagnostic_map.png",dpi=185)
    plt.close(fig)


def plot_speed(out, a, target, stat, gain, core, buffered, slow, base):
    """Separate a same-track speed intervention from failures needing further study."""
    rows,cols=target.shape
    extent=(0.,cols*a.a,0.,-rows*a.e)
    xs=(np.arange(cols)+.5)*a.a;ys=(rows-np.arange(rows)-.5)*(-a.e)
    categories=np.select([stat==UNKNOWN,gain,stat==FAIL],[1,2,3],default=0)
    colors=["#e5eeeb","#777d86","#167da1","#bc4929"]
    fig,axes=plt.subplots(1,2,figsize=(12,4.9),layout="constrained")
    for ax in axes:
        ax.imshow(np.ma.masked_where(~target,categories),extent=extent,origin="upper",interpolation="nearest",
                  cmap=ListedColormap(colors),vmin=-.5,vmax=3.5)
        ax.contour(xs,ys,core,levels=[.5],colors="#30363b",linewidths=.9)
        ax.contour(xs,ys,buffered,levels=[.5],colors="#52585d",linestyles="dashed",linewidths=.8)
        ax.set_aspect("equal");ax.set(xlabel="Local east [m]",ylabel="Local north [m]")
    i,j=np.where(buffered)
    axes[1].set(xlim=(xs[j].min()-2,xs[j].max()+2),ylim=(ys[i].min()-2,ys[i].max()+2))
    axes[0].set_title("Entire survey area");axes[1].set_title("Boulder core (solid) and planning buffer (dashed)")
    fig.suptitle(f"Same route and poses | {base:g} to {slow:g} m/s at fixed ping rate",fontsize=15)
    fig.legend(handles=[Patch(color=c,label=k) for c,k in zip(colors,
        ["Already passed","Unknown","Passes at lower speed","Still fails"])],
        loc="outside lower center",ncol=4,frameon=False)
    fig.savefig(out/"speed_response.png",dpi=190)
    plt.close(fig)


def report(out, binary, sensitivity_speed):
    import subprocess
    study=json.loads((out/"study.json").read_text())
    model=json.loads((out/"acoustic_model.json").read_text())
    route=json.loads((out/"route/global_route.json").read_text())
    with rasterio.open(out/"screen_grid.tif") as ds:
        z,target=ds.read(1),ds.read(2).astype(bool);a,metadata=ds.transform,ds.profile
    states={};rows=[];native_by_step={}
    steps=sorted(study["steps_m"],reverse=True)
    if len(steps)<2: raise ValueError("Two station spacings required for spatial stability")
    for step in steps:
        sub=out/f"step_{step:g}"
        path=sub/"native_cells.csv"
        # Always replay with the named binary. Never attribute a cached result
        # from another implementation or model to the binary in the manifest.
        with TemporaryDirectory(dir=sub) as temp:
            fresh=Path(temp)/"cells.csv"
            subprocess.run([binary,"--grid",out/"screen_grid.tif","--stations",sub/"stations.csv",
                            "--model",out/"acoustic_model.json","--output",fresh],check=True)
            fresh.replace(path)
        native=pd.read_csv(path);native_by_step[step]=native
        np.testing.assert_array_equal(native[["row","col"]].values,np.argwhere(target))
        stat=np.zeros(z.shape,np.uint8)
        stat[target]=np.select([native.score<=1,np.isfinite(native.score)],[PASS,FAIL],default=UNKNOWN)
        states[step]=stat
        stations=pd.read_csv(sub/"stations.csv")
        ds=np.diff(stations.s_m)
        eligible=stations.eligible.to_numpy(dtype=float)
        finite=np.isfinite(native.score)
        rows.append(dict(step_m=step,**summary(target,stat),hits_unscored=int((~finite & (native.seen==1)).sum()),
            no_hit=int((native.seen==0).sum()),survey_only_passing=int((native.survey_score<=1).sum()),
            link_only_passing=int(((native.survey_score>1)&(native.score<=1)).sum()),
            total_planar_m=route["complete_planar_length_m"],
            supported_route_pct=100*np.sum(ds*(eligible[:-1]+eligible[1:])/2)/ds.sum(),
            full_T1_acceptance="unknown"))
    step=steps[-1];stat=states[step];fine=native_by_step[step];stations=pd.read_csv(out/f"step_{step:g}/stations.csv")
    refstep=study["python_reference_step_m"]
    checks=verify_reference(out/f"step_{refstep:g}",native_by_step[refstep],target)
    checks["reference_step_m"]=refstep
    (out/"parity.json").write_text(json.dumps(checks,indent=2)+"\n")
    fail,unknown=stat==FAIL,stat==UNKNOWN
    core=np.zeros_like(target); buffered=core.copy()
    candidates=pd.read_csv(out/"regions/knoll_candidates.csv")
    cells=pd.read_csv(out/"regions/knoll_cells.csv")
    selected=cells[cells.id.isin(candidates.loc[candidates.status=="selected","id"])]
    for k,mask in (("core",core),("buffered",buffered)):
        sub=selected[selected.layer==k];mask[sub.row,sub.col]=True
    assert np.any(core) and not np.any(core&~target)
    limits=model["footprint_limits_m"]+model["sampling_limits_m"]
    ratios=np.column_stack([fine[col]/lim for col,lim in zip(METRICS[1:5],limits)]+
                           [model["range_m"][0]/fine.range_m,fine.range_m/model["range_m"][1]])
    tested=fail[target]; reason=np.zeros(z.shape,np.uint8)
    reason[fail]=1+np.argmax(ratios[tested],axis=1)
    both=(states[steps[-2]]==FAIL)&fail
    edge=target & ~ndi.binary_erosion(target,structure=NEIGHBORS)
    spacing=route["configuration"]["survey_spacing_m"]
    edge_band=target&(ndi.distance_transform_edt(~edge,sampling=(abs(a.e),a.a))<=spacing)
    zones=[("entire target",target),("boulder core",core),("buffer only",buffered&~core),
           ("outside buffered feature",target&~(buffered|core)),("within one lane spacing of AOI edge",edge_band),
           ("interior beyond edge band",target&~edge_band)]
    zone_rows=[]
    for name,mask in zones:
        zone_rows.append(dict(zone=name,**summary(mask,stat),persistent_failures=int((both&mask).sum())))
    pd.DataFrame(zone_rows).to_csv(out/"zones.csv",index=False)
    # Region 0 denotes requested AOI without a positive planning-piece ID.
    with rasterio.open(out/"regions/piece_labels.tif") as ds:
        assert ds.transform==a and ds.shape==z.shape
        pieces=ds.read(1)
    pd.DataFrame([dict(piece=int(k),**summary(target&(pieces==k),stat),persistent_failures=int((both&(pieces==k)).sum()))
                  for k in np.unique(pieces[target])]).to_csv(out/"planning_pieces.csv",index=False)
    pd.DataFrame([dict(gate=g,dominant_at_best_failed_hit=int((reason==k+1).sum()),
                       exceeded_at_best_failed_hit=int(np.sum(ratios[tested,k]>1)),
                       dominant_in_core=int(np.sum((reason==k+1)&core)))
                  for k,g in enumerate(GATES)]).to_csv(out/"gate_counts.csv",index=False)
    pd.DataFrame(rows).to_csv(out/"baseline_and_sensitivity.csv",index=False)
    # Isolate cadence versus geometry: keep the identical route, sample
    # stations and tilt, and rescore ALL hits, not only the former best hit.
    if not 0 < sensitivity_speed < model["speed_mps"]:
        raise ValueError("The frozen-pose sensitivity requires a slower positive speed")
    slow_model=out/"slower_frozen_pose_model.json"
    slow_model.write_text(json.dumps(dict(model,speed_mps=sensitivity_speed),indent=2)+"\n")
    with TemporaryDirectory(dir=out) as tmp:
        slow_csv=Path(tmp)/"slow.csv"
        subprocess.run([binary,"--grid",out/"screen_grid.tif","--model",slow_model,"--stations",
                        out/f"step_{step:g}/stations.csv","--output",slow_csv],check=True)
        slow=pd.read_csv(slow_csv)
        slow_csv.replace(out/"slower_speed_cells.csv")
    np.testing.assert_array_equal(slow[["row","col","seen"]],fine[["row","col","seen"]])
    np.testing.assert_array_equal(np.isfinite(slow.score),np.isfinite(fine.score))
    slow_pass=np.zeros_like(target);slow_pass[target]=slow.score<=1
    assert np.all(slow_pass[stat==PASS])
    gain=(stat==FAIL)&slow_pass
    slow_failed=fail&~slow_pass
    slow_ratios=np.column_stack([slow[col]/lim for col,lim in zip(METRICS[1:5],limits)]+
                                 [model["range_m"][0]/slow.range_m,slow.range_m/model["range_m"][1]])
    slow_reason=np.zeros_like(reason)
    slow_reason[slow_failed]=1+np.argmax(slow_ratios[slow_failed[target]],axis=1)
    pd.DataFrame([dict(gate=g,remaining_failures=int((slow_reason==k+1).sum()),
                       remaining_in_core=int(((slow_reason==k+1)&core).sum()))
                  for k,g in enumerate(GATES)]).to_csv(out/"slower_speed_gate_counts.csv",index=False)
    parts=[]
    for label,mask in [("fail_or_unknown",fail|unknown),("fail_only",fail),
                       ("persistent_scored_failures",both),("unknown_only",unknown)]:
        parts+=components(mask,fail,unknown,edge,core,reason,gain,a,label)
    pd.DataFrame(parts).to_csv(out/"gap_components.csv",index=False)
    pd.DataFrame([dict(zone=name,baseline_mps=model["speed_mps"],test_mps=sensitivity_speed,
                       baseline_passing=int((mask&(stat==PASS)).sum()),new_passing=int((mask&slow_pass).sum()),
                       rescued=int((gain&mask).sum()),rescued_persistent=int((gain&mask&both).sum()),
                       still_failing=int((mask&fail&~slow_pass).sum()),still_unknown=int((mask&unknown).sum()))
                  for name,mask in zones]).to_csv(out/"slower_speed_sensitivity.csv",index=False)
    with rasterio.open(out/"diagnostics.tif","w",**dict(metadata,count=4,dtype="uint8",nodata=0)) as ds:
        for i,(band,label) in enumerate([(stat,"status: 1 unknown, 2 fail, 3 pass"),
            (reason,"limiting gate among failures: 1 major, 2 minor, 3 along, 4 across, 5 near, 6 far"),
            (both.astype(np.uint8),"1: scored failure at both finer station spacings"),
            (gain.astype(np.uint8),"1: rescued by slower speed on identical poses")],1):
            ds.write(band,i);ds.set_band_description(i,label)
    plot(out,z,a,target,core,stat,reason,both,stations,step)
    plot_speed(out,a,target,stat,gain,core,buffered,sensitivity_speed,model["speed_mps"])
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    provenance={str(p):sha(p) for p in [binary,Path(__file__),out/"study.json",out/"screen_grid.tif",
        out/"acoustic_model.json",slow_model,*(out/f"step_{s:g}"/n for s in steps for n in ("stations.csv","native_cells.csv")),
        out/f"step_{refstep:g}/reference_cell_screen.npz"]}
    (out/"report_manifest.json").write_text(json.dumps(provenance,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path);parser.add_argument("--binary",type=Path,required=True)
    parser.add_argument("--sensitivity-speed",type=float,default=.15,help="Frozen-pose lower speed [m/s]; not a mission setting")
    args=parser.parse_args();report(args.out.resolve(),args.binary.resolve(),args.sensitivity_speed)
