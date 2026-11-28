"""Generate a complete constant-speed camera baseline using the Case 1 reference policies."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import transform_geom
from shapely.geometry import shape

HERE = Path(__file__).resolve().parent
DOCS = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from case1_multibeam_screen import LocalTerrain, RayTerrain, reference_stations
from case1_route_geometry import digest, save_json
from case1_route_report import read_pieces
from case1_route_support import support_polygon
from speed_study.box_cells import Subcells


def read(path):
    return json.loads(path.read_text())


def native_axis(bearing):
    """Convert a grid-north line bearing to the planner's undirected east-based axis."""
    if not np.isfinite(bearing):
        raise ValueError("Line bearing must be finite")
    return (90.0-bearing)%180.0


def build_route(planner, base, out, spacing, bearing=None):
    original=read(base/"route/global_route.json")
    params=original["configuration"]
    same=("schema_version","polygon_crs","metric_crs","gate_east_m","gate_north_m",
          "gate_heading_clockwise_from_north_deg","survey_heading_ccw_from_east_deg",
          "phase_fraction","maneuver_buffer_m","min_turn_radius_m")
    polygon=planner/"examples/Case1/mission_aoi.geojson"
    search=planner/"config/shared/global_route_search.jsonc"
    if digest(polygon)!=original["target_polygon_sha256"]:
        raise ValueError("Case 1 AOI has changed since the 4 m run")
    cfg={k:params[k] for k in same}
    cfg.update(survey_spacing_m=spacing,target_polygon=str(polygon),routing_profile=str(search),
               turn_mode="planner_selected")
    if bearing is not None:
        cfg["survey_heading_ccw_from_east_deg"]=native_axis(bearing)
    config=out/"route_settings.json"
    save_json(config,cfg)
    executable=planner/"build/routing/global_route"
    subprocess.run([executable,"--config",config,"--output",out/"route"],check=True)
    route=read(out/"route/global_route.json")
    expected=dict(params,survey_heading_ccw_from_east_deg=cfg["survey_heading_ccw_from_east_deg"],
                  survey_spacing_m=spacing)
    changed=[k for k,v in expected.items() if k!="target_polygon"
             and route["configuration"].get(k)!=v]
    if changed:
        raise ValueError(f"Additional route settings differ from the archived baseline: {changed}")
    return route, polygon, [executable,config,search,polygon,base/"route/global_route.json"]


def prepare(args, route_builder=build_route, decode=read_pieces, body_heading=None, *, surface=None, active_joint=False):
    # Historical reference helpers import speed_study/run.py by its short name.
    # Do not put the optical run.py ahead of it in this preparation process.
    sys.path.insert(0,str(HERE.parent/"speed_study"))
    from clearance import bounds
    from run import Surface
    sys.path.insert(0,str(args.research))
    base=surface or DOCS/"results/case1_simplified_t1_global"
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    route,polygon,files=route_builder(args.planner,base,out,args.spacing,args.bearing)
    grid_path=base/"screen_grid.tif"
    grid=Surface(grid_path)
    area=shape(transform_geom(route["configuration"]["polygon_crs"],grid.crs,
                              read(polygon)["features"][0]["geometry"]))
    terrain=LocalTerrain(grid.z,grid.affine,grid.target.astype(bool),area)
    mission_file=DOCS/"missions/case1_t1_rov_lass_exterior.json"
    mission=read(mission_file)
    profile_path=(mission_file.parent/mission["equipment_profile"]["path"]).resolve()
    geometry_path=(mission_file.parent/mission["study_geometry"]["path"]).resolve()
    profile,geometry=read(profile_path),read(geometry_path)
    settings_file=DOCS/"missions/case1_t1_multibeam_screen.json"
    gate_file=base/("gate_on_original_surface.json" if surface else "gate_on_simplified_surface.json")
    vehicle_file=args.planner/"config/shared/equipment/vehicles/rov_lass.json"
    vehicle=read(vehicle_file)
    if active_joint:
        joint=vehicle["mounting"]["joint"]
        tilt=profile["mounting"]["nominal_pose_model"]["payload_tilt"]
        tilt["limits_deg"]=joint["angle_limits_deg"]["value"]
        tilt["maximum_tilt_rate_deg_s"]=joint["max_rate_deg_s"]["value"]
    mission["route"]["entry_payload_tilt_deg"]=read(gate_file)["initial_lass_tilt_deg"]
    print("Computing terrain-following reference at 0.125 m stations",flush=True)
    st=reference_stations(decode(route),terrain,RayTerrain(terrain),mission,profile,geometry,
                          dict(read(settings_file),station_step_m=.125),body_heading)
    s,xy,h,b=st["s"],st["points"][:,:2],st["h"],st["b"]
    if not np.all(np.diff(s)>0): raise ValueError("Non-increasing station grid")
    pd.DataFrame(dict(s_m=s,east_m=xy[:,0],north_m=xy[:,1],heading_rad=h,
                      pitch_rad=b,kind=st["kind"])).to_csv(out/"stations.csv",index=False)

    # The parent uniform clock uses straight-line 3D distance where height
    # is known and a horizontal transit estimate where it is not.
    speed=mission["survey"]["nominal_speed_mps"]
    off=mission["survey"]["nominal_offset_m"]
    x,y=xy.T
    z=grid.elevation(x+off*np.sin(b)*np.cos(h),y+off*np.sin(b)*np.sin(h))+off*np.cos(b)
    z[~np.isfinite(grid.elevation(x,y))]=np.nan
    ds=np.diff(s); dz=np.diff(z)
    supported=np.isfinite(dz)
    distance=np.where(supported,np.hypot(ds,dz),ds)
    dt=distance/speed
    t=np.r_[0,np.cumsum(dt)]
    np.savez_compressed(out/"clock.npz",s=s,xy=xy,v=np.full(len(s),speed),pitch=b,t=t,
                        dist=distance,dt=dt,supported=supported)
    print("Checking nominal hull witnesses and conservative oriented box bounds",flush=True)
    hull_file=(vehicle_file.parent/vehicle["hull_geometry_file"]["value"]).resolve()
    hull=read(hull_file)
    support=support_polygon(grid.rect.astype(bool),grid.affine,area)
    _,_,required,physical=bounds(grid,xy,h,support,vehicle,hull)
    robust=Subcells(grid,2).clearance(np.column_stack((xy,z)),h,vehicle,hull,True)
    witness=z<required
    if np.any(witness & (robust>0)): raise ValueError("Contradictory clearance checks")
    state=np.select([witness,~np.isfinite(robust),robust>0],[1,2,3],default=4)
    np.savez_compressed(out/"clearance.npz",state=state)
    weights=np.r_[ds[0],ds[:-1]+ds[1:],ds[-1]]/2
    check=route["planar_checks"]
    if (check["gate_position_error_m"]>1e-4 or check["outside_permitted_transit_length_m"]>1e-4 or
        check["survey_length_outside_owner_m"]>1e-4 or
        check["minimum_horizontal_radius_m"]+1e-5<route["configuration"]["min_turn_radius_m"]):
        raise ValueError("Native planar checks failed")
    files += [grid_path,mission_file,settings_file,geometry_path,profile_path,vehicle_file,hull_file,gate_file,
              Path(__file__),out/"route/global_route.json",out/"stations.csv",out/"clock.npz",out/"clearance.npz",
              HERE.parent/"case1_multibeam_screen.py",HERE.parent/"case1_visibility.py",
              HERE.parent/"speed_study/box_cells.py", HERE.parent/"speed_study/clearance.py",
              args.research/"src/route_curves.py",args.research/"src/fermat_connectors.py"]
    save_json(out/"preparation.json",dict(spacing_m=args.spacing,speed_mps=speed,
              strip_count=route["survey_strip_count"],complete_time_s=t[-1],
              estimated_time_with_unknown_height_s=float(dt[~supported].sum()),
              max_sled_rate_deg_s=float(np.max(abs(np.diff(np.rad2deg(b)))/dt)),
              max_body_yaw_rate_deg_s=float(np.max(abs(np.diff(np.rad2deg(np.unwrap(h))))/dt)),
              no_first_hit_among_constructed=int((st["construction_supported"] & ~st["eligible"]).sum()),
              station_m_by_clearance={name:float(weights@(state==value)) for value,name in
                    enumerate(["witness","unknown","bounded","inconclusive"],1)},
              nominal_physical_contact_witness_m=float(weights@(z<physical)),
              sources={str(p):digest(p) for p in files}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--planner",type=Path,default=Path.home()/"cpp_projects/seafloor_planner")
    parser.add_argument("--research",type=Path,default=Path.home()/"python_projects/offline_cpp")
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--spacing",type=float,default=2.)
    parser.add_argument("--bearing",type=float,help="Survey-line bearing clockwise from grid north (modulo 180)")
    args=parser.parse_args()
    if not np.isfinite(args.spacing) or args.spacing<=0: parser.error("Spacing must be positive")
    prepare(args)
