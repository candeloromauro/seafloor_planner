"""Refit the regional survey and optional local visits from measured raster labels, without retuning."""
from types import SimpleNamespace

import numpy as np
import rasterio
from shapely.geometry import LineString,Point,Polygon,shape
from rasterio.warp import transform_geom
from pathlib import Path

from original_surface import core
from heading_candidates import fit_axes
from pivot_routes import BASE, Ellipse, Piece, compose, decode, read, save_json, straight
from regional_case1 import mask_polygon, study


def inventory_builder(surface,arm,args):
    reg=surface/"regions"
    with rasterio.open(reg/"planning_labels.tif") as ds:
        labels=ds.read(1); aff=ds.transform
    with rasterio.open(surface/"screen_grid.tif") as ds:
        z=ds.read(1)
    mask,seed=core(reg,z.shape)
    xy=np.column_stack(aff*(np.where(mask)[1]+.5,np.where(mask)[0]+.5))
    vals,vectors=np.linalg.eigh(np.cov(xy.T))
    ellipse=Ellipse(xy.mean(axis=0),2*np.sqrt(vals[::-1]),np.arctan2(*vectors[::-1,1])%np.pi)
    owner=mask_polygon(labels==seed.owner,aff)
    i,j=np.where(labels==seed.owner);x,y=aff*(j+.5,i+.5)
    axes=fit_axes(x,y,z[i,j])
    disk=Polygon(ellipse.sample(.03))
    save_json(arm/"feature_design.json",dict(local_axes=axes,owner=int(seed.owner),center=ellipse.center.tolist(),
              semiaxes_m=ellipse.radii.tolist(),ellipse_outside_owner_m2=disk.difference(owner).area,
              regional_orbit_allowed=owner.covers(disk),
              status_D_and_D2="eligible" if owner.covers(disk) else "rejected: fitted ellipse leaves local owner"))
    def build(name,global_route):
        path=arm/f"{name}_inventory.json"
        if name in ("B","C","C_contour","D","D_contour"):
            settings=SimpleNamespace(planner=args.planner,spacing=2.,variant=name[0],
                       local_bearing=round(axes["contour_deg" if "contour" in name else "fall_line_deg"],3))
            study(settings,reg,path)
        else:
            pieces=[p for p in decode(read(BASE/"route/global_route.json")) if p.kind=="survey"]
            if name=="T":
                x,y=ellipse.center
                cut=LineString([(x,owner.bounds[1]-1),(x,owner.bounds[3]+1)]).intersection(owner)
                lo,hi=cut.bounds[1]-4,cut.bounds[3]+4
                # A survey pass stops at the AOI. Do not bridge disconnected
                # intervals if a future AOI is concave along this cut.
                cfg=global_route["configuration"]
                geom=read(Path(cfg["target_polygon"]))["features"][0]["geometry"]
                aoi=shape(transform_geom(cfg["polygon_crs"],cfg["metric_crs"],geom))
                clip=LineString([(x,lo),(x,hi)]).intersection(aoi)
                spans=list(clip.geoms) if hasattr(clip,"geoms") else [clip]
                span,=[s for s in spans if s.geom_type=="LineString" and s.distance(Point(x,y))<1e-7]
                extra=straight(span.coords[0],span.coords[-1],"survey",0,-2)
                save_json(arm/"cross_pass_clip.json",dict(proposed_m=hi-lo,clipped_m=span.length))
            elif name in ("O","A_order_O"):
                extra=Piece("orbit",int(seed.owner),-2,ellipse)
            else:
                raise ValueError(name)
            pieces.append(extra)
            save_json(path,dict(pieces=[dict(kind=p.kind,region=p.region,block=p.block,curve=p.curve.parameters()) for p in pieces]))
        pieces,area,source=compose(name,global_route,source=path,center=ellipse.center)
        for p in pieces:
            if p.kind not in ("survey","orbit"):continue
            limit=(owner if p.region==seed.owner else area.difference(owner)) if name[0] in ("B","C","D") else area
            if not limit.buffer(1e-7).covers(LineString(p.curve.sample(.125))):
                raise ValueError(f"Imaging pass outside declared owner: {name}")
        return pieces,area,source
    return build
