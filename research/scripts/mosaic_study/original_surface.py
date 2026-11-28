"""Prepare the measured Case 1 DEM on the frozen comparison grid, then re-detect features."""
import argparse
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from shapely.geometry import shape

from prepare_spacing import DOCS, LocalTerrain, RayTerrain, digest, read, save_json
from resolve_case1_initial_pose import solve_pose

SIMPLE=DOCS/"results/case1_simplified_t1_global"


def core(folder,shape_):
    rows=pd.read_csv(folder/"knoll_candidates.csv").query("status=='selected'")
    if len(rows)!=1: raise ValueError(f"Expected one selected Case 1 boulder, found {len(rows)} in {folder}")
    seed=rows.iloc[0]
    cells=pd.read_csv(folder/"knoll_cells.csv").query("layer=='core'")
    cells=cells[cells.id==seed.id]
    mask=np.zeros(shape_,bool)
    mask[cells.row,cells.col]=True
    return mask,seed


def surface(root,planner):
    root.mkdir(parents=True,exist_ok=False)
    exe=planner/"build/terrain/terrain_analyze"
    config=planner/"config/shared"; data=planner/"examples/Case1"
    params=[config/v for v in ("terrain_segmentation_reference.jsonc","planning_cleanup.jsonc","knolls_example.jsonc")]
    common=["--config",params[0],"--cleanup",params[1],"--knolls",params[2],"--strips"]
    prep=planner/"config/cases/Case1/preparation.jsonc"; raw=data/"ZTopoInt.grd"
    subprocess.run([exe,"--input",raw,"--preparation",prep,*common,"--output",root/"prepared"],check=True)
    with rasterio.open(SIMPLE/"screen_grid.tif") as ds:
        old,target,old_rect=ds.read(1),ds.read(2)>0,ds.read(3)>0
        aff,crs,profile=ds.transform,ds.crs,ds.profile.copy()
    with rasterio.open(root/"prepared/dem_analysis.tif") as ds:
        col,row=~ds.transform*(aff.c,aff.f)
        win=Window(round(col),round(row),old.shape[1],old.shape[0])
        if ds.crs!=crs or not ds.window_transform(win).almost_equals(aff,precision=1e-8):
            raise ValueError("Grids not aligned; do not interpolate a second time")
        z=ds.read(1,window=win,masked=True).astype(float).filled(np.nan)
    if z.shape!=old.shape: raise ValueError("Incomplete comparison window")
    z[~target]=np.nan
    area=shape(read(data/"analysis_aoi.geojson")["features"][0]["geometry"])
    terrain=LocalTerrain(z,aff,target,area)
    rect=np.zeros_like(target);rect[:-1,:-1]=RayTerrain(terrain).valid
    with rasterio.open(root/"original_window.tif","w",**dict(profile,count=1)) as ds:
        ds.write(z,1)
    with rasterio.open(root/"screen_grid.tif","w",**profile) as ds:
        for i,(band,name) in enumerate(zip([z,target,rect],["elevation_m","target_bin","supported_interpolation_rectangle"]),1):
            ds.write(band.astype(float),i);ds.set_band_description(i,name)
    subprocess.run([exe,"--input",root/"original_window.tif",*common,"--output",root/"regions"],check=True)
    mission_path=DOCS/"missions/case1_t1_rov_lass_exterior.json"; mission=read(mission_path)
    geometry=read((mission_path.parent/mission["study_geometry"]["path"]).resolve())
    joint=read(planner/"config/shared/equipment/vehicles/rov_lass.json")["mounting"]["joint"]
    pose=solve_pose(terrain,mission["route"]["entry_pose"],geometry,mission["survey"]["nominal_offset_m"],
                    joint["angle_limits_deg"]["value"],geometry["terrain_normal"]["radius_m"])
    save_json(root/"gate_on_original_surface.json",pose)
    m,s=core(root/"regions",z.shape);o,t=core(SIMPLE/"regions",z.shape)
    dz=(z-old)[target & np.isfinite(z) & np.isfinite(old)]
    info=dict(target_cells=int(target.sum()),common_elevations=len(dz),original_rectangles=int(rect.sum()),
              simplified_rectangles=int(old_rect.sum()),mean_original_minus_simplified_m=float(dz.mean()),
              elevation_rmse_m=float(np.mean(dz**2)**.5),abs_elevation_difference_p95_m=float(np.percentile(abs(dz),95)),
              original_core_m2=float(m.sum()/4),simplified_core_m2=float(o.sum()/4),
              core_iou=float((m&o).sum()/(m|o).sum()),summit_xy_separation_m=float(np.hypot(s.seed_east_m-t.seed_east_m,s.seed_north_m-t.seed_north_m)),
              original_height_m=float(s.height_m),simplified_height_m=float(t.height_m),
              original_regions=len(pd.read_csv(root/"regions/planning_regions.csv")),
              simplified_regions=len(pd.read_csv(SIMPLE/"regions/planning_regions.csv")),
              gate_pitch_original_deg=pose["initial_lass_tilt_deg"],window_col=int(win.col_off),window_row=int(win.row_off),
              sources={str(p):digest(p) for p in [raw,prep,*params,exe,data/"analysis_aoi.geojson",
                          SIMPLE/"screen_grid.tif",root/"original_window.tif",root/"screen_grid.tif"]})
    save_json(root/"terrain_comparison.json",info)
    print({k:v for k,v in info.items() if k!="sources"})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--planner",type=Path,default=Path.home()/"cpp_projects/seafloor_planner")
    args=p.parse_args();surface(args.out.resolve(),args.planner)
