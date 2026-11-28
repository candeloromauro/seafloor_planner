"""Compare Case 1 routes using local multibeam geometry, not camera alignment.

All route types are visited, including connections. Unsupported exterior poses
receive no modeled returns. A continuous pitch schedule is bounded in angle
and horizontal distance; at the agreed 3-D speed this conservatively respects
the rate limit. No height, clock or clearance is invented outside map support.

Output cell fractions are an exploratory hit-bin diagnostic: one passing beam
hit does NOT prove that its entire 0.5 m cell, or a 5 cm product, is qualified.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from case1_route_geometry import digest, load_inputs, save_json
from case1_route_report import LocalTerrain, read_pieces, sample_pieces
from case1_visibility import VisibilityBounds, reachable_envelope
from resolve_case1_initial_pose import validate_geometry
from multibeam_geometry import RayTerrain, HIT, fan_basis, footprint_axes, surface_projection

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import rasterio
from rasterio.features import geometry_mask
from shapely.geometry import mapping
import shapely


DEFAULT_CONFIG = Path(__file__).resolve().parents[1]/"missions/case1_t1_multibeam_screen.json"
FIELDS = ("score", "major_m", "minor_m", "along_spacing_m", "across_spacing_m", "incidence_deg", "range_m")


def station_distances(length,step,coordinate_scale):
    """Keep both endpoints, but don't sample a last interval below coordinate precision."""
    if not np.isfinite(length) or length<=0 or not np.isfinite(step) or step<=0:
        raise ValueError("A moving piece must have positive length and station spacing")
    regular=np.arange(0,length,step)
    tolerance=8*np.spacing(max(1.,abs(coordinate_scale),length))
    if len(regular)>1 and length-regular[-1]<=tolerance:
        regular=regular[:-1]
    return np.r_[regular,length]


def reference_stations(pieces, terrain, rays, mission, profile, geometry, settings, body_heading=None, *, interior_stations=()):
    xy, heading, kinds = sample_pieces(pieces, settings["curve_lookup_step_m"])
    cumulative = np.r_[0, np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))]
    s = station_distances(cumulative[-1],settings["station_step_m"],np.max(abs(xy)))
    # A camera gate is an exact event in space, not a stop or a tilt command.
    for cut in interior_stations:
        tol=8*np.spacing(max(1.,np.max(abs(xy))))
        if not tol<cut<cumulative[-1]-tol: raise ValueError("Invalid interior station")
        s=np.sort(np.r_[s[abs(s-cut)>tol],cut])
    points = np.column_stack([np.interp(s, cumulative, xy[:, j]) for j in (0, 1)])
    h = np.interp(s, cumulative, np.unwrap(heading))
    types = kinds[np.minimum(np.searchsorted(cumulative, s), len(kinds)-1)]
    if body_heading is not None:
        # A laterally translating ROV can look into an orbit rather than along its tangent.
        h = body_heading(s, points, h, types)
    standoff = mission["survey"]["nominal_offset_m"]
    tilt = profile["mounting"]["nominal_pose_model"]["payload_tilt"]
    _, _, support = rays.values(points)
    inside = shapely.covers(terrain.area, shapely.points(points))
    distance_to_edge = shapely.distance(shapely.points(points), terrain.area.boundary)
    neutral = ~support | ~inside | (distance_to_edge <= standoff+np.hypot(terrain.affine.a, terrain.affine.e))
    bounds = VisibilityBounds(terrain, standoff, settings["station_step_m"], settings["curve_lookup_step_m"],
        profile["vehicle"]["nominal_planning_envelope"]["minimum_turn_radius_m"],
        settings["visibility_derivative_margin_fraction"], settings["maximum_view_tilt_deg"],
        profile["vehicle"]["nominal_planning_envelope"]["minimum_hull_clearance_m"])
    intervals = np.zeros((len(s), 2))
    for i in np.flatnonzero(~neutral):
        intervals[i] = bounds.at(points[i], h[i], tilt["limits_deg"])
    rate_per_m = tilt["maximum_tilt_rate_deg_s"]/mission["survey"]["nominal_speed_mps"]*settings["schedule_slew_fraction"]
    initial = mission["route"]["entry_payload_tilt_deg"]
    lower, upper = reachable_envelope(s, intervals[:, 0], intervals[:, 1], rate_per_m, initial, initial)
    beta = np.full(len(s), initial)
    normal_config = geometry["terrain_normal"]
    for i in range(1, len(s)):
        desired = 0.
        if not neutral[i]:
            viewed = points[i]+standoff*np.sin(np.radians(beta[i-1]))*np.array([np.cos(h[i]), np.sin(h[i])])
            normal, _ = terrain.normal(viewed, normal_config["radius_m"], normal_config["min_valid_samples"])
            desired = np.degrees(np.arctan2(normal[0]*np.cos(h[i])+normal[1]*np.sin(h[i]), -normal[2]))
        change = rate_per_m*(s[i]-s[i-1])
        beta[i] = np.clip(desired, max(lower[i], beta[i-1]-change), min(upper[i], beta[i-1]+change))
    b = np.radians(beta)
    _, _, bore, _, _, _ = fan_basis(h, b, np.array([0.]))
    viewed = points+standoff*bore[:, :2]
    bottom, _, viewed_ok = rays.values(viewed)
    z = bottom-standoff*bore[:, 2]
    p = np.column_stack((points, z))
    construction_supported = support & viewed_ok
    eligible = construction_supported.copy()
    hit_range = np.full(len(s), np.nan)
    ids = np.flatnonzero(eligible)
    if len(ids):  # A whole exterior transfer can lack supported terrain.
        ranges, _, _, state = rays.trace(p[ids], bore[ids], standoff+1e-5)
        hit_range[ids[state == HIT]] = ranges[state == HIT]
    eligible &= np.abs(hit_range-standoff) <= mission["survey"]["offset_tracking_tolerance_m"]
    p[~eligible, 2] = np.nan
    # These derivatives describe a local continuous reference, not actual ping
    # timing through unknown exterior heights. Unknown neighbors stay unknown.
    dp = np.gradient(p, s, axis=0)
    dh, db = np.gradient(h, s), np.gradient(b, s)
    return {"s": s, "points": p, "h": h, "b": b, "dp": dp, "dh": dh, "db": db,
            "eligible": eligible, "kind": types, "neutral": neutral, "range": hit_range,
            "construction_supported": construction_supported,
            "max_command_rate_upper_bound_deg_s": float(np.max(np.abs(np.diff(beta)/np.diff(s)))*mission["survey"]["nominal_speed_mps"])}


def update_cells(best, cells, values):
    """Keep one joint observation per cell, not separately cherry-picked gates."""
    if not len(cells):
        return
    order = np.lexsort((values[:, 0], cells))
    unique = np.r_[True, np.diff(cells[order]) != 0]
    ids = order[unique]
    improved = values[ids, 0] < best[cells[ids], 0]
    best[cells[ids[improved]]] = values[ids[improved]]


def screen(name, stations, rays, case, target_mask, mission, profile, settings, out):
    sonar, limits = profile["multibeam"]["nominal_acquisition_model"], mission["task"]["quality"]
    angles = np.radians(np.linspace(*sonar["sector_bounds_deg"], sonar["beam_count"]))
    angle_step = angles[1]-angles[0]
    widths = np.radians([sonar["along_track_beamwidth_deg"], sonar["across_track_beamwidth_deg"]])
    low_range, high_range = sonar["slant_range_bounds_m"]
    nbeam = len(angles)
    best = np.full((case.dem.size, len(FIELDS)), np.inf)
    survey_best = best.copy()
    seen = np.zeros(case.dem.size, bool)
    counts = Counter()
    ids = np.flatnonzero(stations["eligible"])
    batch = settings["station_batch_size"]
    for start in range(0, len(ids), batch):
        ix = ids[start:start+batch]
        p, h, b = stations["points"][ix], stations["h"][ix], stations["b"][ix]
        f, right, bore, along, directions, across = fan_basis(h, b, angles)
        origins = np.repeat(p, nbeam, axis=0)
        d = directions.reshape(-1, 3)
        r, hits, normals, state = rays.trace(origins, d, high_range)
        counts.update(map(int, state))
        along_axes = np.repeat(along, nbeam, axis=0)
        across_axes = across.reshape(-1, 3)
        major, minor = footprint_axes(r, d, normals, along_axes, across_axes, widths)
        # Local ground speed includes trajectory climb, yaw and payload pitch.
        # A pitch-only gimbal does not remove across-track slope or outer-beam
        # incidence. The projection below retains both effects.
        dh, db = stations["dh"][ix], stations["db"][ix]
        dbore = db[:, None]*along-np.sin(b)[:, None]*dh[:, None]*right
        dd = (np.sin(angles)[None, :, None]*dh[:, None, None]*f[:, None]
              +np.cos(angles)[None, :, None]*dbore[:, None]).reshape(-1, 3)
        dp = np.repeat(stations["dp"][ix], nbeam, axis=0)
        speed_per_s = np.linalg.norm(dp, axis=1)
        dq = surface_projection(dp+r[:, None]*dd, d, normals)
        along_gap = np.linalg.norm(dq, axis=1)*mission["survey"]["nominal_speed_mps"]/speed_per_s/sonar["ping_rate_hz"]
        across_gap = r*np.linalg.norm(surface_projection(across_axes, d, normals), axis=1)*angle_step
        # A neighboring center crossing a discontinuity must not be hidden by
        # a small differential spacing at one hit. Missing neighbors are unknown.
        adjacent = np.linalg.norm(np.diff(hits.reshape(-1, nbeam, 3), axis=1), axis=2)
        finite_gap = np.maximum(np.c_[adjacent[:, :1], adjacent], np.c_[adjacent, adjacent[:, -1:]]).ravel()
        across_gap = np.maximum(across_gap, finite_gap)
        incidence = np.degrees(np.arccos(np.clip(-np.sum(d*normals, axis=1), -1, 1)))
        ratios = np.column_stack((major/limits["max_footprint_major_axis_m"], minor/limits["max_footprint_minor_axis_m"],
             along_gap/limits["max_along_track_sample_spacing_m"], across_gap/limits["max_across_track_sample_spacing_m"],
             low_range/r, r/high_range))
        score = np.max(ratios, axis=1)
        values = np.column_stack((score, major, minor, along_gap, across_gap, incidence, r))
        good_hit = state == HIT
        row = np.floor((np.nan_to_num(hits[:, 1], nan=case.transform.f)-case.transform.f)/case.transform.e).astype(int)
        col = np.floor((np.nan_to_num(hits[:, 0], nan=case.transform.c)-case.transform.c)/case.transform.a).astype(int)
        inside = good_hit & (row >= 0) & (col >= 0) & (row < case.dem.shape[0]) & (col < case.dem.shape[1])
        flat = np.clip(row, 0, case.dem.shape[0]-1)*case.dem.shape[1]+np.clip(col, 0, case.dem.shape[1]-1)
        inside &= target_mask.ravel()[flat]
        seen[flat[inside]] = True
        evaluated = inside & np.isfinite(values).all(axis=1)
        update_cells(best, flat[evaluated], values[evaluated])
        survey = evaluated & np.repeat(stations["kind"][ix] == "survey", nbeam)
        update_cells(survey_best, flat[survey], values[survey])
        if start % (batch*50) == 0:
            print(f"{name}: acoustic station batch {start}/{len(ids)}", flush=True)
    target = target_mask.ravel()
    passed = target & (best[:, 0] <= 1)
    evaluated = target & np.isfinite(best[:, 0])
    weights = np.r_[np.diff(stations["s"])[0]/2,
                    (np.diff(stations["s"])[:-1]+np.diff(stations["s"])[1:])/2,
                    np.diff(stations["s"])[-1]/2]
    supported_fraction = np.sum(weights*stations["eligible"])/weights.sum()
    summary = {"design": name, "target_DEM_cells": int(target.sum()),
        "modeled_first_hit_cell_pct": float(100*np.sum(seen & target)/target.sum()),
        "locally_scored_cell_pct": float(100*evaluated.sum()/target.sum()),
        "joint_local_screen_pass_cell_pct": float(100*passed.sum()/target.sum()),
        "survey_only_local_screen_pass_cell_pct": float(100*np.sum(target & (survey_best[:, 0] <= 1))/target.sum()),
        "supported_reference_planar_length_pct": 100*supported_fraction,
        "unsupported_reference_planar_length_pct": float(100*np.sum(weights*~stations["construction_supported"])/weights.sum()),
        "constructed_but_first_hit_unresolved_or_offset_failed_planar_length_pct": float(100*np.sum(weights*(stations["construction_supported"] & ~stations["eligible"]))/weights.sum()),
        "maximum_command_tilt_rate_upper_bound_deg_s": stations["max_command_rate_upper_bound_deg_s"],
        "ray_status_counts": {str(k): v for k, v in counts.items()},
        "sampling_scope": "first_order_local_spacing_not_actual_global_ping_sequence",
        "full_T1_acceptance": "unknown",
        "cell_scope": "at_least_one_jointly_passing_hit_in_DEM_cell_not_full_cell_or_5cm_product_coverage"}
    for j, field in enumerate(FIELDS[1:], 1):
        summary["best_joint_observation_"+field+"_p95"] = float(np.percentile(best[evaluated, j], 95)) if np.any(evaluated) else None
    save_json(out/f"{name}_summary.json", summary)
    np.savez_compressed(out/f"{name}_cell_screen.npz", best=best.reshape(*case.dem.shape, len(FIELDS)),
                        survey_best=survey_best.reshape(*case.dem.shape, len(FIELDS)), target=target_mask, seen=seen.reshape(case.dem.shape))
    with (out/f"{name}_reference_stations.csv").open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(["planar_station_m", "east_m", "north_m", "supported_reference_z_m", "heading_rad", "payload_tilt_deg", "reference_supported", "kind"])
        for i in range(len(stations["s"])):
            writer.writerow([stations["s"][i], *stations["points"][i], stations["h"][i], np.degrees(stations["b"][i]), bool(stations["eligible"][i]), stations["kind"][i]])
    return best.reshape(*case.dem.shape, len(FIELDS)), summary


def plots(results, summaries, area, case, mission, out):
    origin = np.array(mission["evaluation"]["pilot_gate_map"]["plot_origin_east_north_m"])
    extent = [case.transform.c-origin[0], case.transform.c+case.dem.shape[1]*case.transform.a-origin[0],
              case.transform.f+case.dem.shape[0]*case.transform.e-origin[1], case.transform.f-origin[1]]
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), layout="constrained", sharex=True, sharey=True)
    names = ["global", "adaptive"]
    boundary = np.asarray(area.exterior.coords)-origin
    target = geometry_mask([mapping(area)], case.dem.shape, case.transform, invert=True)
    for col, name in enumerate(names):
        best = results[name]
        state = np.where(np.isfinite(best[:, :, 0]), np.where(best[:, :, 0] <= 1, 2, 1), 0)
        plot = axes[0, col].imshow(np.ma.masked_where(~target, state), extent=extent, origin="upper", vmin=-.5, vmax=2.5,
            cmap=ListedColormap(["#dedede", "#db6851", "#489b80"]), interpolation="nearest")
        axes[0, col].set_title(f"{name.title()} | Local geometric screen\n{summaries[col]['joint_local_screen_pass_cell_pct']:.1f}% of DEM cells contain a passing hit", fontsize=11)
        major = np.where(np.isfinite(best[:, :, 1]), best[:, :, 1]*100, np.nan)
        image = axes[1, col].imshow(np.ma.masked_where(~target, major), extent=extent, origin="upper", vmin=4, vmax=14,
                                    cmap="viridis", interpolation="nearest")
        axes[1, col].set_title("Major footprint axis of best joint observation", fontsize=11)
        for row in range(2):
            ax = axes[row, col]
            ax.plot(*boundary.T, color="black", lw=.7)
            ax.set(xlabel="East [m]", ylabel="North [m]", aspect="equal")
            ax.set_xlim(area.bounds[0]-origin[0]-2, area.bounds[2]-origin[0]+2)
            ax.set_ylim(area.bounds[1]-origin[1]-2, area.bounds[3]-origin[1]+2)
    bar = fig.colorbar(plot, ax=axes[0, :], shrink=.68, ticks=[0, 1, 2], orientation="horizontal", pad=.02, aspect=65)
    bar.ax.set_xticklabels(["Unassessed / no scored hit", "No passing sampled hit", "Passing sampled hit"])
    fig.colorbar(image, ax=axes[1, :], shrink=.65, label="Full major axis [cm]", orientation="horizontal", pad=.02, aspect=65)
    fig.suptitle("Case 1 | Preliminary multibeam geometry, not qualified coverage\n0.5 m DEM bins; exterior poses and product uncertainty unassessed", fontsize=14)
    fig.savefig(out/"case1_multibeam_geometry.png", dpi=210)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--step", type=float, help="Station convergence case; saved in its own subdirectory")
    args = parser.parse_args()
    config_path = args.config.resolve()
    settings = json.loads(config_path.read_text())
    if args.step is not None:
        settings["station_step_m"] = args.step
    if settings["station_step_m"] <= 0:
        raise ValueError("Station spacing must be positive")
    route_config = (config_path.parent/settings["route_config"]).resolve()
    _, mission, profile, geometry, area, case, provenance = load_inputs(route_config, allow_exterior=True)
    validate_geometry(geometry)
    sonar = profile["multibeam"]["nominal_acquisition_model"]
    if (sonar["beam_distribution"] != "equiangular" or sonar["beamwidth_steering_policy"] != "constant_nominal_widths_for_initial_geometric_proxy_only"
        or not 0 < settings["schedule_slew_fraction"] < 1):
        raise ValueError("Unsupported acquisition or scheduling model")
    mounting = geometry["mounting"]
    if (np.any(mounting["body_to_pivot_translation_body_m"]) or np.any(mounting["pivot_to_sonar_translation_tilted_pivot_m"])
        or not np.array_equal(mounting["pivot_zero_axes_in_body_rotation_matrix"], np.eye(3))
        or not np.array_equal(mounting["sonar_axes_in_tilted_pivot_rotation_matrix"], np.eye(3))
        or mission["route"]["entry_pose"]["pitch_deg"] != 0 or mission["route"]["entry_pose"]["roll_deg"] != 0):
        raise ValueError("This screen requires the explicit coincident, level-body model")
    route_dir = (config_path.parent/settings["route_directory"]).resolve()
    out = (config_path.parent/settings["output_directory"]).resolve()
    if args.step is not None:
        out = out/f"station_{args.step:g}m"
    out.mkdir(parents=True, exist_ok=True)
    route_manifest = json.loads((route_dir/"manifest.json").read_text())
    mission_path = (route_config.parent/json.loads(route_config.read_text())["mission_path"]).resolve()
    if route_manifest["input_hashes"][str(mission_path)] != digest(mission_path):
        raise ValueError("Routes were generated for a different mission")
    with rasterio.open(mission["map"]["analysis_dem_path"]) as ds:
        dem = ds.read(1, masked=True).filled(np.nan)
    target = geometry_mask([mapping(area)], case.dem.shape, case.transform, invert=True)
    with rasterio.open(mission["target"]["analysis_mask_path"]) as ds:
        support = (ds.read(1) > 0) & target
    terrain = LocalTerrain(dem, case.transform, support, area)
    rays = RayTerrain(terrain)
    results, summaries = {}, []
    for name in ("global", "adaptive"):
        path = route_dir/f"{name}_route.json"
        data = json.loads(path.read_text())
        pieces = read_pieces(data)
        print(f"{name}: building continuous pitch reference at {settings['station_step_m']:g} m stations", flush=True)
        stations = reference_stations(pieces, terrain, rays, mission, profile, geometry, settings)
        results[name], summary = screen(name, stations, rays, case, target, mission, profile, settings, out)
        summary["complete_planar_length_m"] = data["selected_construction"]["planar_length_m"]
        summary["pass_cell_fraction_per_planar_km"] = summary["joint_local_screen_pass_cell_pct"]/100/(summary["complete_planar_length_m"]/1000)
        summaries.append(summary)
        provenance[str(path)] = digest(path)
        print(f"{name}: {summary['joint_local_screen_pass_cell_pct']:.2f}% of DEM cells contain a joint passing hit", flush=True)
    common = np.isfinite(results["global"][:, :, 0]) & np.isfinite(results["adaptive"][:, :, 0]) & target
    common_summary = {"common_scored_DEM_cells": int(common.sum()),
        **{name+"_pass_pct_on_common_cells": float(100*np.mean(results[name][:, :, 0][common] <= 1)) for name in results}}
    for name in results:
        common_summary[name+"_p95"] = {field: float(np.percentile(results[name][:, :, j][common], 95))
                                      for j, field in enumerate(FIELDS[1:], 1)}
    comparison = {"settings": settings, "rows": summaries, "common_support": common_summary,
                  "scope": settings["scope"], "full_T1_acceptance": "unknown"}
    save_json(out/"comparison.json", comparison)
    flat_rows = [{k: v for k, v in s.items() if not isinstance(v, dict)} for s in summaries]
    with (out/"comparison.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(flat_rows[0]))
        writer.writeheader()
        writer.writerows(flat_rows)
    plots(results, summaries, area, case, mission, out)
    for path in [config_path, Path(__file__), Path(__file__).with_name("multibeam_geometry.py"),
                 Path(__file__).with_name("case1_visibility.py"), Path(__file__).with_name("case1_route_report.py")]:
        provenance[str(path)] = digest(path)
    save_json(out/"manifest.json", {"input_hashes": provenance, "settings": settings,
                                  "status": "coarse_local_geometry_screen_not_qualified_surface_coverage"})
    print(f"Saved screen to {out}", flush=True)


if __name__ == "__main__":
    main()
