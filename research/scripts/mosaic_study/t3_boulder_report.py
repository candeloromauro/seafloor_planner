"""Local path views and per-face results for the Case 1 T3 geometric comparison."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import rasterio

from t3_local_paths import CFG, OUT, SURFACE, core, read
from t3_view_score import FACES

COLORS=["#216378","#a24a19","#22784c"]


def traces(data,group):
    """Separate nonconsecutive runs so plotting never draws an imaginary connector."""
    idx=np.flatnonzero(group)
    for run in np.split(idx,np.flatnonzero(np.diff(idx)!=1)+1):
        if len(run): yield data[run[0]:run[-1]+2]


def report(root):
    routes=read(root/"routes.json");sc=read(root/"scoring.json");cfg=read(CFG)
    summit=np.asarray(routes["summit_xy"]);gate=np.asarray(routes["gate_xy"])-summit
    with rasterio.open(SURFACE/"screen_grid.tif") as ds:
        z=ds.read(1);aff=ds.transform;mask,seed=core(SURFACE/"regions",ds.shape)
    rows,cols=np.where(mask);window=np.s_[rows.min()-12:rows.max()+13,cols.min()-12:cols.max()+13]
    iy,ix=np.indices(z.shape);x,y=aff*(ix+.5,iy+.5)
    x=x[window]-summit[0];y=y[window]-summit[1];h=z[window]-seed.base_m
    winner=sc["strip_winners_at_phase_zero"]["nominal"];names=[winner,"spiral","radial"]
    labels=[f"Parallel strips ({int(winner.split('_')[1])} deg from N)","Inward-looking spiral","Radial: 14 alternating spokes"]
    fig,axs=plt.subplots(1,3,figsize=(11.5,4.25),sharex=True,sharey=True,layout="constrained")
    html=go.Figure(go.Surface(x=x,y=y,z=h,colorscale="Earth",showscale=False,
                   hovertemplate="East %{x:.1f} m<br>North %{y:.1f} m<br>Above base %{z:.1f} m<extra>DEM</extra>"))
    for j,(name,title,ax) in enumerate(zip(names,labels,axs)):
        with np.load(root/name/"path.npz") as d:r=dict(d)
        xyz=np.column_stack([r["xy"]-summit,r["z"]-seed.base_m])
        on=r["acquisition_leg"]>=0
        ax.contourf(x,y,h,levels=20,cmap="Greys",alpha=.33)
        ax.contour(x,y,mask[window],levels=[.5],colors=".28",linewidths=1.)
        seg=np.stack([xyz[:-1,:2],xyz[1:,:2]],axis=1)
        for inside,col,width,style in [(~on,"#77747e",.9,"dashed"),(on,COLORS[j],1.25,"solid")]:
            ax.add_collection(LineCollection(seg[inside],colors=col,linewidths=width,linestyles=style))
            if name=="radial":
                flat=[]
                for t in traces(xyz,inside&(r["kind"]!="pivot")):flat.extend([*t,[None,None,None]])
                xx,yy,zz=zip(*flat)
                html.add_trace(go.Scatter3d(x=xx,y=yy,z=zz,mode="lines",line=dict(
                    color=col,width=4 if style=="solid" else 2,dash="solid" if style=="solid" else "dash"),
                    name="Radial survey" if style=="solid" else "Camera-off connection"))
        if name=="radial":
            # A travel arrow is not a camera arrow: outward strokes are flown backward.
            for leg in np.unique(r["acquisition_leg"][on]):
                idx=np.flatnonzero(r["acquisition_leg"]==leg);i=idx[len(idx)//2]
                delta=xyz[i+1,:2]-xyz[i,:2];u=delta/np.linalg.norm(delta)
                ax.annotate("",xy=xyz[i,:2]+u*.65,xytext=xyz[i,:2]-u*.65,
                            arrowprops=dict(arrowstyle="-|>",color=COLORS[j],lw=1))
        ax.scatter(0,0,s=40,marker="x",color="#852544",zorder=4)
        ax.scatter(*gate,s=52,marker="*",color="#262626",zorder=4)
        ax.set(aspect="equal",xlabel="East of summit (m)",title=title,xlim=(-13,15),ylim=(-12,13))
    axs[0].set_ylabel("North of summit (m)")
    fig.legend(handles=[Line2D([],[],ls="--",color="#77747e",label="Camera-off connection"),
            Line2D([],[],ls="-",color=".28",label="Measured core boundary"),
            Line2D([],[],ls="",marker="x",color="#852544",label="Summit"),
            Line2D([],[],ls="",marker="*",color=".2",label="Local start / finish")],
            loc="outside lower center",ncols=4,frameon=False)
    fig.savefig(root/"boulder_paths.png",dpi=210);plt.close(fig)
    html.update_layout(title="Case 1 boulder: radial survey at nominal 3 m sensor standoff",
             scene=dict(aspectmode="data",xaxis_title="Local east (m)",yaxis_title="Local north (m)",
                        zaxis_title="Height above detected base (m)"))
    html.write_html(root/"radial_3d.html",include_plotlyjs=True)

    df=pd.read_csv(root/"face_scores.csv")
    held=df[(df.phase!=0)&(df.min_pair_deg==cfg["view_pair_deg"][0])]
    fig,axs=plt.subplots(1,2,figsize=(10.7,4),layout="constrained",sharey=True)
    xx=np.arange(5)
    for ax,mode,title in zip(axs,("nominal","clearance_screened"),("Nominal viewing geometry","Only clearance-bounded camera poses")):
        for j,n in enumerate(names):
            scores=held[(held["mode"]==mode)&(held.pattern==n)][list(FACES)]
            means=scores.mean().to_numpy()
            ax.bar(xx+.24*(j-1),means,.23,color=COLORS[j],label=labels[j].split(":")[0],
                   yerr=np.vstack([means-scores.min(),scores.max()-means]),capsize=2)
        ax.set(xticks=xx,xticklabels=[f.title() for f in FACES],ylim=(0,100),title=title)
        ax.grid(axis="y",alpha=.22);ax.set_axisbelow(True)
    axs[0].set_ylabel("Qualified surface of each face (%)")
    fig.legend(*axs[0].get_legend_handles_labels(),loc="outside lower center",ncols=3,frameon=False)
    fig.savefig(root/"face_comparison.png",dpi=190);plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,default=OUT)
    report(p.parse_args().out.resolve())
