"""Visibility-bounded nominal LASS/reference geometry for the closed pilot.

An offline preview schedule anticipates visibility restrictions and the required
arrival pose. A conservative slew limiter follows this schedule, and ideal heave
retains the requested central-ray range. The historical output filenames retain
`causal` for compatibility; this version is not a purely causal controller,
physical vehicle simulation or acoustic-quality evaluator.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import time

import numpy as np
import rasterio
from rasterio.features import geometry_mask
from shapely.geometry import mapping

from case1_route_geometry import load_inputs, digest, save_json
from case1_route_report import LocalTerrain, read_pieces, sample_pieces
from case1_visibility import make_schedule


def reference_at(terrain, xy, heading, beta, distance):
    angle = np.radians(beta)
    view = np.array([np.sin(angle)*np.cos(heading), np.sin(angle)*np.sin(heading), -np.cos(angle)])
    viewed_xy = xy+distance*view[:2]
    z = terrain.height(viewed_xy)-distance*view[2]
    return z, view, viewed_xy


def advance(terrain, xy, heading, target, previous_z, previous_xy, previous_beta, distance, speed, rate):
    """Construct a conservative slew-limited step at the declared 3-D speed.

    Speed is along the 3-D reference, not the horizontal projection. The scalar
    Horizontal travel time is a lower bound on elapsed 3-D time. Limiting angle
    change against that lower bound guarantees a slew no faster than the limit
    after heave is included, without an unstable implicit time/tilt fixed point.
    This is a conservative construction law, not the stored temporal-clamp
    tracking experiment; that independent replay remains outstanding.
    """
    delta = target-previous_beta
    horizontal = np.linalg.norm(xy-previous_xy)
    if horizontal <= 1e-9:
        raise ValueError("Route step collapsed below geometric precision")
    allowed = rate*horizontal/speed
    beta = previous_beta+np.clip(delta, -allowed, allowed)
    z, view, viewed = reference_at(terrain, xy, heading, beta, distance)
    dt = np.hypot(horizontal, z-previous_z)/speed
    return dt, (beta, z, view, viewed)


def first_range(terrain, xy, z, view, distance, tolerance):
    # Permit the quadratic solver to bracket a root a few micrometres beyond
    # the nominal endpoint. An earlier hit is still returned and still fails.
    return terrain.first_hit(np.r_[xy, z], view, distance+tolerance)


def run_reference(pieces, terrain, mission, profile, geometry, dt_limit, settings, progress=None):
    # Fail closed if the installation is no longer the explicit virtual model.
    mount = geometry["mounting"]
    if (np.any(mount["body_to_pivot_translation_body_m"]) or np.any(mount["pivot_to_sonar_translation_tilted_pivot_m"])
            or not np.array_equal(mount["pivot_zero_axes_in_body_rotation_matrix"], np.eye(3))
            or not np.array_equal(mount["sonar_axes_in_tilted_pivot_rotation_matrix"], np.eye(3))):
        raise ValueError("Causal pilot supports only the agreed explicit coincident geometry")
    if mission["route"]["entry_pose"]["pitch_deg"] != 0 or mission["route"]["entry_pose"]["roll_deg"] != 0:
        raise ValueError("Causal pilot requires level body attitude")
    speed = mission["survey"]["nominal_speed_mps"]
    if speed != mission["route"]["transit_speed_mps"]:
        raise ValueError("This pilot expects equal transit and survey speeds")
    distance = mission["survey"]["nominal_offset_m"]
    tilt = profile["mounting"]["nominal_pose_model"]["payload_tilt"]
    rate, limits = tilt["maximum_tilt_rate_deg_s"], tilt["limits_deg"]
    radius, minimum = geometry["terrain_normal"]["radius_m"], geometry["terrain_normal"]["min_valid_samples"]
    # Dense curve sampling is only a parameterization lookup. Every time step
    # is constrained by the elapsed-time bound, including very slow steep legs.
    points, headings, kinds = sample_pieces(pieces, settings["curve_lookup_step_m"])
    headings = np.unwrap(headings)
    arclength = np.r_[0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    schedule_s, schedule_beta, schedule_report = make_schedule(pieces, terrain, mission, profile, geometry,
                                                               settings, (points, headings, arclength))
    beta = mission["route"]["entry_payload_tilt_deg"]
    z = mission["route"]["entry_pose"]["elevation_m"]
    xy = points[0].copy()
    heading = headings[0]
    _, view, viewed = reference_at(terrain, xy, headings[0], beta, distance)
    s, clock, next_output, cursor = 0., 0., 0., 0
    samples, bad_hits = [], []
    length = vertical = 0.
    length_by_kind = {k: 0. for k in set(kinds)}
    max_rate = max_dt = 0.
    max_lag, sum_lag_time, violating_time = 0., 0., 0.
    steps = 0
    while s < arclength[-1]-1e-8:
        normal, _ = terrain.normal(viewed, radius, minimum)
        forward = np.array([np.cos(heading), np.sin(heading)])
        normal_target = np.clip(np.degrees(np.arctan2(normal[:2] @ forward, -normal[2])), *limits)
        kind = kinds[min(cursor+1, len(kinds)-1)]
        ds = min(speed*dt_limit, arclength[-1]-s)
        for _ in range(30):
            next_s = s+ds
            target = np.interp(next_s, schedule_s, schedule_beta)
            next_cursor = int(np.searchsorted(arclength, next_s, side="right")-1)
            next_cursor = min(next_cursor, len(arclength)-2)
            fraction = (next_s-arclength[next_cursor])/(arclength[next_cursor+1]-arclength[next_cursor])
            next_xy = points[next_cursor]+fraction*(points[next_cursor+1]-points[next_cursor])
            next_heading = headings[next_cursor]+fraction*(headings[next_cursor+1]-headings[next_cursor])
            dt, state = advance(terrain, next_xy, next_heading, target, z, xy, beta, distance, speed, rate)
            if dt <= dt_limit*(1+1e-5):
                break
            ds *= .5
        else:
            raise ValueError("Time resolution could not be maintained")
        next_beta, next_z, next_view, next_viewed = state
        actual_length = np.linalg.norm([*(next_xy-xy), next_z-z])
        length += actual_length
        length_by_kind[kind] += actual_length
        vertical += abs(next_z-z)
        max_rate = max(max_rate, abs(next_beta-beta)/dt)
        max_dt = max(max_dt, dt)
        # This is deviation from the unconstrained normal preference, not
        # actuator tracking error: visibility intentionally changes the target.
        lag = abs(normal_target-next_beta)
        max_lag = max(max_lag, lag)
        sum_lag_time += lag*dt
        violating_time += dt*(lag > tilt["tracking_error_tolerance_deg"])
        if clock >= next_output or s == 0:
            try:
                actual_range = first_range(terrain, xy, z, view, distance, geometry["initial_pose_solver"]["range_check_tolerance_m"])
                if abs(actual_range-distance) > geometry["initial_pose_solver"]["range_check_tolerance_m"]:
                    bad_hits.append({"time_s": clock, "first_hit_range_m": actual_range})
            except ValueError as exc:
                actual_range = np.nan
                bad_hits.append({"time_s": clock, "reason": str(exc)})
            samples.append([clock, s, *xy, z, (90-np.degrees(heading)) % 360, beta,
                            float(np.degrees(np.arccos(np.clip(view @ normal, -1, 1)))),
                            actual_range, z-terrain.height(xy), target, kind])
            next_output = clock+settings["first_hit_check_interval_s"]
        s, cursor, clock = next_s, next_cursor, clock+dt
        xy, z, beta, view, viewed = next_xy, next_z, next_beta, next_view, next_viewed
        heading = next_heading
        steps += 1
        if steps % 100000 == 0 and progress:
            progress(s/arclength[-1], clock)
    normal, _ = terrain.normal(viewed, radius, minimum)
    final_range = first_range(terrain, xy, z, view, distance, geometry["initial_pose_solver"]["range_check_tolerance_m"])
    samples.append([clock, s, *xy, z, (90-np.degrees(headings[-1])) % 360, beta,
                    float(np.degrees(np.arccos(np.clip(view @ normal, -1, 1)))),
                    final_range, z-terrain.height(xy), target, "return"])
    endpoint_z_error = z-mission["route"]["exit_pose"]["elevation_m"]
    endpoint_tilt_error = beta-mission["route"]["entry_payload_tilt_deg"]
    values = np.array([row[:11] for row in samples], float)
    range_tolerance = mission["survey"]["offset_tracking_tolerance_m"]
    range_failed = ~np.isfinite(values[:, 8]) | (np.abs(values[:, 8]-distance) > range_tolerance)
    summary = {
        "complete_3d_reference_length_m": length, "complete_duration_h": clock/3600,
        "absolute_vertical_travel_m": vertical, "length_by_kind_3d_m": length_by_kind,
        "body_pitch_roll_deg": [0., 0.], "maximum_modeled_tilt_rate_deg_s": max_rate,
        "maximum_normal_preference_deviation_deg": max_lag,
        "mean_normal_preference_deviation_deg": sum_lag_time/clock,
        "time_fraction_normal_preference_deviation_exceeds_2deg": violating_time/clock,
        "sampled_plane_incidence_p95_deg": float(np.percentile(values[:, 7], 95)),
        "sampled_minimum_sensor_vertical_altitude_m": float(np.min(values[:, 9])),
        "sampled_standoff_max_abs_error_m": float(np.nanmax(np.abs(values[:, 8]-distance))),
        "sampled_standoff_tolerance_exceedance_count": int(range_failed.sum()),
        "sampled_standoff_tolerance_check": "fail" if np.any(range_failed) else "pass_at_checked_samples_only",
        "first_hit_check_failures": len(bad_hits), "first_hit_check_interval_s": settings["first_hit_check_interval_s"],
        "finish_reference_height_error_m": endpoint_z_error, "finish_lass_tilt_error_deg": endpoint_tilt_error,
        "time_integration_max_step_s": max_dt, "integration_step_count": steps,
        "source_curve_lookup_step_m": settings["curve_lookup_step_m"],
        "visibility_schedule": schedule_report,
        "full_T1_acceptance": "not_passed_known_geometric_failures_and_unassessed_quality" if np.any(range_failed) else "unknown",
        "physical_execution_feasibility": "unknown",
        "note": "Offline visibility-bounded preview tilt schedule with conservative horizontal-progress slew limit. Ideal unconstrained heave, not vehicle tracking simulation. Monotone ray clearance is a sufficient condition on the supported bilinear surface; independent first-hit checks are sampled."
    }
    return samples, summary, bad_hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1]/"missions/case1_t1_route_study.json")
    parser.add_argument("--dt", type=float, default=None)
    args = parser.parse_args()
    config_path = args.config.resolve()
    config, mission, profile, geometry, area, case, provenance = load_inputs(config_path)
    out = (config_path.parent/config["output_directory"]).resolve()
    with rasterio.open(mission["map"]["analysis_dem_path"]) as ds:
        dem = ds.read(1, masked=True).filled(np.nan)
    support = case.aoi_mask & geometry_mask([mapping(area)], dem.shape, case.transform, invert=True)
    terrain = LocalTerrain(dem, case.transform, support, area)
    dt = args.dt or geometry["time_discretization"]["integration_step_s"]
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("Time step must be positive")
    summaries = {}
    for name in ["global", "adaptive"]:
        data = json.loads((out/f"{name}_route.json").read_text())
        pieces = read_pieces(data)
        start = time.monotonic()
        samples, summary, bad_hits = run_reference(pieces, terrain, mission, profile, geometry, dt, config["causal_reference"],
                lambda fraction, clock: print(f"{name}: {100*fraction:.1f}% of route, elapsed {time.monotonic()-start:.0f}s", flush=True))
        suffix = "" if args.dt is None else f"_dt{dt:g}"
        with (out/f"{name}_causal_reference{suffix}.csv").open("w") as handle:
            writer = csv.writer(handle)
            writer.writerow(["time_s", "path_station_m", "east_m", "north_m", "virtual_reference_elevation_m",
                             "heading_cw_from_north_deg", "achieved_lass_tilt_deg", "plane_incidence_deg",
                             "first_hit_range_m", "vertical_altitude_m", "controller_target_tilt_deg", "kind"])
            writer.writerows(samples)
        save_json(out/f"{name}_causal_diagnostics{suffix}.json", {"metrics": summary, "first_hit_failures": bad_hits,
                        "route_sha256": digest(out/f"{name}_route.json"), "script_sha256": digest(Path(__file__)),
                        "visibility_script_sha256": digest(Path(__file__).with_name("case1_visibility.py")),
                        "input_hashes": provenance})
        summaries[name] = summary
        print(name, summary, flush=True)
    save_json(out/f"causal_comparison{suffix}.json", summaries)


if __name__ == "__main__":
    main()
