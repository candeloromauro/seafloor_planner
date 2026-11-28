"""Generate the Case 1 mosaic decision figure and boulder breakdown from the score rasters."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch, Rectangle
import numpy as np
import rasterio

from run import DOCS, LABELS


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result",type=Path,default=DOCS/"results/case1_t2_uniform")
    args=parser.parse_args()
    out=args.result
    src=DOCS/"results/case1_simplified_t1_global"
    score=json.loads((out/"score.json").read_text())
    sub=score["subdivision"]
    with rasterio.open(out/"diagnostics.tif") as ds:
        reason,views,bounded,unknown,occluded,visible,best=ds.read()
        t=ds.transform
        extent=[0,ds.width*t.a,0,-ds.height*t.e]
        west,south=ds.bounds.left,ds.bounds.bottom
    mask=reason>=0
    expected_area=mask.sum()*abs(t.a*t.e)
    if expected_area!=score["target_plan_area_m2"] or not np.isclose((best[mask]==1).mean(),score["best_plan_fraction"]):
        raise ValueError("Map AOI or mosaic credit disagrees with score.json")
    if not np.array_equal(np.bincount(reason[mask],minlength=len(LABELS)),
                          [score["reason_counts"][label] for label in LABELS]):
        raise ValueError("Reason raster and score counts disagree")
    with rasterio.open(src/"screen_grid.tif") as ds:
        elev=np.where(ds.read(2)>0,ds.read(1),np.nan)
        core=np.zeros(ds.shape,bool)
    with (src/"regions/knoll_candidates.csv").open() as f:
        peaks={row["id"] for row in csv.DictReader(f) if row["status"]=="selected"}
    with (src/"regions/knoll_cells.csv").open() as f:
        for row in csv.DictReader(f):
            if row["id"] in peaks and row["layer"]=="core":
                core[int(row["row"]),int(row["col"])]=True
    core=core.repeat(sub,axis=0).repeat(sub,axis=1)&mask
    with (out/"coverage_breakdown.csv").open("w") as f:
        writer=csv.writer(f);writer.writerow(["target","stage_or_reason","subcells","plan_area_m2","percent_of_target"])
        for name,selection in [("AOI",mask),("selected boulder core",core)]:
            stages=[(s,reason==i) for i,s in enumerate(LABELS)]
            stages += [("two or more usable views (pooled)",views>=2),
                       ("best clearance-screened mosaic",bounded==1),
                       ("at least one modeled occlusion",occluded==1),
                       ("possible missing evidence (not exclusive)",unknown==1)]
            for label,found in stages:
                n=int((selection & found).sum())
                writer.writerow([name,label,n,n*abs(t.a*t.e),100*n/selection.sum()])

    fig,axs=plt.subplots(2,2,figsize=(11,7.7),layout="constrained")
    xy=np.genfromtxt(score["inputs"]["stations"]["path"],names=True,delimiter=",",dtype=None,encoding="utf8")
    def draw(ax,arr,colors):
        cmap=ListedColormap(colors)
        ax.imshow(np.ma.masked_where(~mask,arr),extent=extent,cmap=cmap,
                  norm=BoundaryNorm(np.arange(len(colors)+1)-.5,len(colors)),interpolation="nearest")
    def legend(ax,colors,items):
        ax.legend(handles=[Patch(facecolor=c,label=s) for c,s in zip(colors,items)],
                  loc="upper center",bbox_to_anchor=(.5,-.19),ncol=3,frameon=False,
                  fontsize=8,columnspacing=1,handlelength=1.2)
    a,b,c,d=axs.ravel()
    a.imshow(elev,cmap="cividis",extent=extent,interpolation="nearest")
    on=xy["kind"]=="survey"
    a.plot(np.where(on,xy["east_m"]-west,np.nan),xy["north_m"]-south,color="white",lw=.45,alpha=.8)
    a.set_title("A. Fixed uniform survey lines")
    # Collapse only for display; retain every reason and uncertainty in the GeoTIFF.
    grouped=np.select([reason>=7,reason==6,reason==4,reason==5,reason==1,reason==2],
                      [0,1,2,3,4,5],default=6)
    colors=["#cde1d9","#ebaa43","#9b3975","#f26051","#919aa3","#121a25","#449ac6"]
    names=["Two usable views","One usable view","GSD too coarse","Excess blur","Missing evidence","Occluded","Range / envelope"]
    draw(b,grouped,colors)
    b.set_title("B. Local image sampling, before connectivity")
    legend(b,colors,names)
    cc=["#eeeae4","#88a1ba","#006b57"]
    draw(c,np.where(reason==8,2,np.where(reason==7,1,0)),cc)
    c.set_title("C. Area supported by one mosaic")
    legend(c,cc,["Other / unknown","Pooled views only","Best component"])
    rows,cols=np.nonzero(core)
    xmin,xmax=(cols.min()*t.a-4,(cols.max()+1)*t.a+4)
    ymin,ymax=(extent[3]+(rows.max()+1)*t.e-4,extent[3]+rows.min()*t.e+4)
    a.add_patch(Rectangle((xmin,ymin),xmax-xmin,ymax-ymin,fill=False,edgecolor="#ffb554",lw=1.6))
    draw(d,grouped,colors)
    d.contour(np.arange(core.shape[1])*t.a+.5*t.a,extent[3]+(np.arange(core.shape[0])+.5)*t.e,
              core,levels=[.5],colors=["#583917"],linewidths=.7)
    d.set_xlim(xmin,xmax);d.set_ylim(ymin,ymax)
    d.set_title("D. Boulder detail (same colors as B)")
    for ax in axs.ravel():
        ax.set_aspect("equal");ax.set_xlabel("Local east (m)");ax.set_ylabel("Local north (m)")
        ax.tick_params(labelsize=8)
    fig.savefig(out/"baseline_diagnostics.png",dpi=190)
    plt.close(fig)


if __name__=="__main__":
    main()
