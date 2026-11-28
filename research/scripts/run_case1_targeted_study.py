"""Construct, screen and report global-plus-targeted Case 1 routes.

Run stages separately to preserve completed calculations. Existing baseline
results are read-only and hash-checked before reuse; new output is isolated.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from case1_route_geometry import digest, load_inputs, save_json, transit_domain, ConnectorFactory
from case1_route_report import LocalTerrain, read_pieces
from case1_multibeam_screen import reference_stations, screen
from multibeam_geometry import RayTerrain
from case1_targeted_routes import persistent_failures, propose_repairs, insert_repairs, matched_dense, route_record

import numpy as np
import rasterio
from rasterio.features import geometry_mask
from shapely.geometry import mapping


DEFAULT = Path(__file__).resolve().parents[1]/"missions/case1_t1_targeted_study.json"


def verify_manifest(path):
    data = json.loads(path.read_text())
    for filename, expected in data["input_hashes"].items():
        if digest(filename) != expected:
            raise ValueError(f"Stale provenance in {path}: {filename}")
    return data


def context(config_path):
    settings = json.loads(config_path.read_text())
    resolve = lambda path: (config_path.parent/path).resolve()
    route_config = resolve(settings["route_config"])
    config, mission, profile, geometry, area, case, provenance = load_inputs(route_config, allow_exterior=True)
    screen_path = resolve(settings["screen_config"])
    screen_settings = json.loads(screen_path.read_text())
    route_dir = resolve(settings["route_directory"])
    verify_manifest(route_dir/"manifest.json")
    baseline = resolve(settings["baseline_screen_directory"])
    for step in settings["targeting"]["failure_station_steps_m"]:
        verify_manifest(baseline/f"station_{step:g}m/manifest.json")
    mission_path = route_config.parent/config["mission_path"]
    transit = transit_domain(mission, mission_path, area, allow_exterior=True)
    gate_pose = mission["route"]["entry_pose"]
    gate = np.array([gate_pose["easting_m"], gate_pose["northing_m"]])
    tangent = np.array([np.sin(np.radians(gate_pose["heading_deg"])), np.cos(np.radians(gate_pose["heading_deg"]))])
    radius = profile["vehicle"]["nominal_planning_envelope"]["minimum_turn_radius_m"]
    target = geometry_mask([mapping(area)], case.dem.shape, case.transform, invert=True)
    with rasterio.open(mission["map"]["analysis_dem_path"]) as ds:
        dem = ds.read(1, masked=True).filled(np.nan)
    with rasterio.open(mission["target"]["analysis_mask_path"]) as ds:
        support = (ds.read(1) > 0) & target
    terrain = LocalTerrain(dem, case.transform, support, area)
    rays = RayTerrain(terrain)
    out = resolve(settings["output_directory"])
    if out in (baseline, route_dir) or baseline in out.parents or route_dir in out.parents:
        raise ValueError("New experiment must not overwrite baseline results")
    out.mkdir(parents=True, exist_ok=True)
    sources = ["run_case1_targeted_study.py", "case1_targeted_routes.py", "case1_route_geometry.py",
               "case1_route_report.py", "case1_turn_aware.py", "case1_multibeam_screen.py",
               "case1_visibility.py", "multibeam_geometry.py", "resolve_case1_initial_pose.py"]
    for path in [config_path, screen_path, *(Path(__file__).with_name(name) for name in sources)]:
        provenance[str(path)] = digest(path)
    return locals()


def construct(c):
    settings, out = c["settings"], c["out"]
    if (out/"construction_manifest.json").exists():
        raise ValueError("Construction already exists; use evaluate/report or a new output directory")
    source = c["route_dir"]/"global_route.json"
    data = json.loads(source.read_text())
    pieces = read_pieces(data)
    screens = []
    for step in settings["targeting"]["failure_station_steps_m"]:
        path = c["baseline"]/f"station_{step:g}m/global_cell_screen.npz"
        screens.append(dict(np.load(path)))
        c["provenance"][str(path)] = digest(path)
    failed = persistent_failures(screens)
    candidates, patch_audit = propose_repairs(failed, c["case"], c["area"], c["terrain"], c["rays"],
        c["mission"], c["profile"], c["geometry"], c["screen_settings"], settings["targeting"])
    factory = ConnectorFactory(c["transit"], c["radius"], c["config"]["connections"])
    hybrid, insertions = insert_repairs(pieces, candidates, c["gate"], c["tangent"], factory, settings["targeting"])
    selected = {**data["selected_construction"], "construction": "frozen_global_strips_plus_targeted_insertions",
                "additional_passes": len(insertions), "repair_insertions": insertions}
    hybrid_data = route_record("hybrid", hybrid, c["area"], c["transit"], c["gate"], c["tangent"],
                              c["radius"], c["config"]["connections"]["check_step_m"], selected)
    save_json(out/"hybrid_route.json", hybrid_data)
    np.savez_compressed(out/"repair_targets.npz", persistent_failed=failed, target=c["target"])
    save_json(out/"repair_search.json", {"patches": patch_audit, "insertions": insertions,
              "persistent_failed_cells": int(failed.sum()), "screened_connection_candidates": len(candidates),
              "local_candidate_model": "isolated_strips_with_neutral_endpoint_tilt_proposal_only",
              "complete_global_oriented_strips_preserved": True})
    print(f"Hybrid: {len(insertions)} added passes, {hybrid_data['selected_construction']['planar_length_m']:.1f} m", flush=True)
    dense, selected, search = matched_dense(c["area"], data["selected_construction"]["heading_deg_from_east"],
        data["selected_construction"]["spacing_m"], hybrid_data["selected_construction"]["planar_length_m"],
        c["gate"], c["tangent"], factory, c["config"]["turn_aware_refinement"], settings["dense_global"])
    dense_data = route_record("dense", dense, c["area"], c["transit"], c["gate"], c["tangent"],
        c["radius"], c["config"]["connections"]["check_step_m"], {**selected,
        "heading_deg_from_east": data["selected_construction"]["heading_deg_from_east"],
        "length_match_target_m": hybrid_data["selected_construction"]["planar_length_m"],
        "within_declared_match_tolerance": selected["relative_length_mismatch"] <= settings["dense_global"]["relative_length_tolerance"]})
    save_json(out/"dense_route.json", dense_data)
    save_json(out/"dense_spacing_search.json", search)
    for name in ("global", "adaptive"):
        path = c["route_dir"]/f"{name}_route.json"
        c["provenance"][str(path)] = digest(path)
    save_json(out/"construction_manifest.json", {"input_hashes": c["provenance"], "settings": settings,
        "scope": settings["scope"], "status": "constructed_and_planar_checked_not_acoustically_validated"})


def evaluate(c, override_step=None):
    verify_manifest(c["out"]/"construction_manifest.json")
    steps = c["settings"]["evaluation_station_steps_m"] if override_step is None else [override_step]
    for step in steps:
        out = c["out"]/f"station_{step:g}m"
        out.mkdir(exist_ok=True)
        settings = dict(c["screen_settings"], station_step_m=step)
        summaries, provenance = [], dict(c["provenance"])
        for name in ("global", "adaptive", "hybrid", "dense"):
            path = (c["route_dir"] if name in ("global", "adaptive") else c["out"])/f"{name}_route.json"
            data = json.loads(path.read_text())
            provenance[str(path)] = digest(path)
            old_dir = c["baseline"]/f"station_{step:g}m"
            if name in ("global", "adaptive") and old_dir.exists():
                old_manifest = verify_manifest(old_dir/"manifest.json")
                old_settings = old_manifest["settings"]
                if old_settings != settings or old_manifest["input_hashes"].get(str(path)) != digest(path):
                    raise ValueError("Baseline cannot be reused under different settings or routes")
                summary = json.loads((old_dir/f"{name}_summary.json").read_text())
                cell_path = old_dir/f"{name}_cell_screen.npz"
                provenance[str(cell_path)] = digest(cell_path)
                provenance[str(old_dir/f"{name}_summary.json")] = digest(old_dir/f"{name}_summary.json")
            else:
                print(f"{name}: evaluating full route at {step:g} m stations", flush=True)
                stations = reference_stations(read_pieces(data), c["terrain"], c["rays"], c["mission"],
                                               c["profile"], c["geometry"], settings)
                _, summary = screen(name, stations, c["rays"], c["case"], c["target"], c["mission"],
                                     c["profile"], settings, out)
                cell_path = out/f"{name}_cell_screen.npz"
            summary.update(complete_planar_length_m=data["selected_construction"]["planar_length_m"],
                survey_length_m=data["length_by_kind_m"]["survey"],
                connection_length_m=sum(value for kind, value in data["length_by_kind_m"].items() if kind != "survey"),
                cell_screen_path=str(cell_path), survey_strip_count=data["survey_strip_count"])
            summaries.append(summary)
            print(f"{name}: {summary['joint_local_screen_pass_cell_pct']:.3f}% passing hit bins", flush=True)
        save_json(out/"comparison.json", {"rows": summaries, "settings": settings,
                  "scope": c["settings"]["scope"], "full_T1_acceptance": "unknown"})
        save_json(out/"manifest.json", {"input_hashes": provenance, "settings": settings})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT)
    parser.add_argument("--stage", choices=("construct", "evaluate", "report", "all"), default="all")
    parser.add_argument("--step", type=float, help="Additional evaluation station spacing")
    args = parser.parse_args()
    c = context(args.config.resolve())
    if args.stage in ("construct", "all"):
        construct(c)
    if args.stage in ("evaluate", "all"):
        evaluate(c, args.step)
    if args.stage in ("report", "all"):
        from report_case1_targeted_study import report
        report(c)


if __name__ == "__main__":
    main()
