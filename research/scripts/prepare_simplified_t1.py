"""Prepare a frozen XY mission on the fitted boulder, without borrowing real-map heights.

This research adapter owns the ROV pose schedule. The native acoustic screen
and the Python reference consume the same poses, effective model and DEM.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import rasterio
from rasterio.features import geometry_mask
from rasterio.warp import transform_geom
from shapely.geometry import mapping, shape

from case1_multibeam_screen import reference_stations, screen, RayTerrain, LocalTerrain
from case1_route_geometry import digest, save_json
from case1_route_report import read_pieces
from resolve_case1_initial_pose import solve_pose

DOCS = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(path.read_text())


def prepare(planner, research, out, steps, python_step):
    if not steps or min(steps) <= 0 or len(set(steps)) != len(steps) or python_step not in steps:
        raise ValueError("Choose distinct positive steps including the Python comparison step")
    out.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(research))
    mission_path = DOCS / "missions/case1_t1_rov_lass_exterior.json"
    mission = read(mission_path)
    profiles = []
    for key in ("equipment_profile", "study_geometry"):
        path = (mission_path.parent / mission[key]["path"]).resolve()
        if digest(path) != mission[key]["sha256"]:
            raise ValueError(f"Frozen mission profile changed: {path}")
        profiles.append(path)
    profile, geometry = map(read, profiles)
    sonar = profile["multibeam"]["nominal_acquisition_model"]
    quality = mission["task"]["quality"]
    if (sonar["beam_distribution"] != "equiangular" or
            not mission["route"]["acquisition_on_turns_and_transfers"]):
        raise ValueError("This experiment requires the frozen equiangular, acquisition-on-links model")
    settings_path = DOCS / "missions/case1_t1_multibeam_screen.json"
    settings = read(settings_path)
    case = planner / "config/cases/Case1"
    shared = planner / "config/shared"
    data = planner / "examples/Case1"
    dem = data / "simplified.tif"
    route_exe = planner / "build/routing/global_route"
    terrain_exe = planner / "build/terrain/terrain_analyze"
    subprocess.run([route_exe, "--config", case/"global_route.jsonc", "--output", out/"route"], check=True)
    subprocess.run([terrain_exe, "--input", dem, "--config", shared/"terrain_segmentation_reference.jsonc",
                    "--cleanup", shared/"planning_cleanup.jsonc", "--knolls", shared/"knolls_example.jsonc",
                    "--strips", "--output", out/"regions"], check=True)
    route_path = out/"route/global_route.json"
    route = read(route_path)
    polygon = data / "mission_aoi.geojson"
    if route["target_polygon_sha256"] != digest(polygon):
        raise ValueError("Route was not generated for the requested mission polygon")
    area = shape(transform_geom(route["configuration"]["polygon_crs"], route["metric_crs"],
                                read(polygon)["features"][0]["geometry"]))
    analysis_area = shape(read(data/"analysis_aoi.geojson")["features"][0]["geometry"])
    disagreement = area.symmetric_difference(analysis_area).area
    if disagreement > 1e-4:
        raise ValueError(f"Mission and terrain boundaries disagree by {disagreement} m2")
    with rasterio.open(dem) as ds:
        if ds.crs != rasterio.crs.CRS.from_string(route["metric_crs"]):
            raise ValueError("DEM and route CRS differ")
        z, affine, metadata = ds.read(1, masked=True).filled(np.nan), ds.transform, ds.profile
    target = geometry_mask([mapping(area)], z.shape, affine, invert=True)
    terrain = LocalTerrain(z, affine, target, area)
    rays = RayTerrain(terrain)
    # North-west sample of each fully supported interpolation rectangle.
    rectangles = np.zeros(z.shape, bool)
    rectangles[:-1, :-1] = rays.valid
    with rasterio.open(out/"screen_grid.tif", "w", **dict(metadata, count=3, dtype="float64", nodata=np.nan)) as ds:
        for i, (band, label) in enumerate(((z, "elevation_m"), (target, "target_bin"),
                                           (rectangles, "supported_interpolation_rectangle")), 1):
            ds.write(band.astype(float), i)
            ds.set_band_description(i, label)
    tilt = profile["mounting"]["nominal_pose_model"]["payload_tilt"]
    gate = mission["route"]["entry_pose"]
    frozen = route["configuration"]
    if [gate["easting_m"], gate["northing_m"], gate["heading_deg"]] != [
            frozen["gate_east_m"], frozen["gate_north_m"], frozen["gate_heading_clockwise_from_north_deg"]]:
        raise ValueError("Gate or heading differs between route and pose model")
    pose = solve_pose(terrain, gate, geometry, mission["survey"]["nominal_offset_m"],
                      tilt["limits_deg"], geometry["terrain_normal"]["radius_m"])
    mission["route"]["entry_payload_tilt_deg"] = pose["initial_lass_tilt_deg"]
    save_json(out/"gate_on_simplified_surface.json", pose)
    model = dict(beams=sonar["beam_count"], sector_deg=sonar["sector_bounds_deg"],
                 beamwidth_deg=[sonar["along_track_beamwidth_deg"], sonar["across_track_beamwidth_deg"]],
                 range_m=sonar["slant_range_bounds_m"], ping_hz=sonar["ping_rate_hz"],
                 speed_mps=mission["survey"]["nominal_speed_mps"],
                 footprint_limits_m=[quality["max_footprint_major_axis_m"],quality["max_footprint_minor_axis_m"]],
                 sampling_limits_m=[quality["max_along_track_sample_spacing_m"],quality["max_across_track_sample_spacing_m"]])
    save_json(out/"acoustic_model.json", model)
    files = [mission_path, *profiles, settings_path, dem, polygon, data/"analysis_aoi.geojson",
             case/"global_route.jsonc", shared/"global_route_search.jsonc", route_path, route_exe, terrain_exe,
             shared/"terrain_segmentation_reference.jsonc", shared/"planning_cleanup.jsonc", shared/"knolls_example.jsonc",
             Path(__file__), *(Path(__file__).with_name(x+".py") for x in
             ("case1_multibeam_screen", "multibeam_geometry", "case1_route_report", "case1_visibility",
              "resolve_case1_initial_pose","case1_route_geometry")), research/"src/fermat_connectors.py",research/"src/route_curves.py"]
    save_json(out/"study.json", dict(sources={str(f):digest(f) for f in files}, steps_m=steps,
              python_reference_step_m=python_step, aoi_disagreement_m2=disagreement, target_cells=int(target.sum()),
              cell_area_m2=abs(affine.a*affine.e), study="simplified Case 1 only; frozen XY, recomputed ROV/LASS pose",
              product_grid_m=mission["task"]["output_grid_spacing_m"], product_requirements=quality,
              scope="geometric hit-bin screen; not verified product area, accuracy, safety or complete mission time"))
    pieces = read_pieces(route)
    for step in steps:
        sub = out/f"step_{step:g}"
        sub.mkdir()
        sts = reference_stations(pieces, terrain, rays, mission, profile, geometry, dict(settings, station_step_m=step))
        with (sub/"stations.csv").open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow("s_m,east_m,north_m,z_m,heading_rad,pitch_rad,dx_ds,dy_ds,dz_ds,dh_ds,db_ds,eligible,kind".split(","))
            for i, s in enumerate(sts["s"]):
                w.writerow([s,*sts["points"][i],sts["h"][i],sts["b"][i],*sts["dp"][i],sts["dh"][i],
                            sts["db"][i],int(sts["eligible"][i]),sts["kind"][i]])
        if step == python_step:
            screen("reference", sts, rays, SimpleNamespace(dem=z, transform=affine), target, mission,
                   profile, settings, sub)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("planner","research","out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--steps", nargs="+", type=float, default=[0.5,0.25,0.125])
    parser.add_argument("--python-step", type=float, default=0.5)
    args = parser.parse_args()
    prepare(args.planner.resolve(), args.research.resolve(), args.out.resolve(), args.steps, args.python_step)
