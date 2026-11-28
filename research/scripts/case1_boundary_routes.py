"""Case 1 boundary study: unchanged coverage target, exterior maneuver permission.

Only planar geometry is evaluated here. In particular, finite values in the
extrapolated raster frame cannot supply a safe height for an exterior turn.
The earlier inside-AOI mission, routes and 3-D checks remain separate snapshots.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from case1_route_geometry import (ConnectorFactory, build_blocks, check_route, digest,
                                 flat_swath, load_inputs, nominal_union, save_json,
                                 transit_domain)
from case1_turn_aware import refine
from case1_route_report import read_pieces

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LightSource, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, PathPatch
from matplotlib.path import Path as PlotPath
from matplotlib.ticker import MaxNLocator
import numpy as np
import rasterio
from rasterio.features import geometry_mask
from rasterio.warp import transform_geom
from shapely.geometry import Point, mapping, shape
from shapely.geometry.polygon import orient


DEFAULT_CONFIG = Path(__file__).resolve().parents[1] / "missions/case1_t1_boundary_study.json"


def prepare_domain(config_path):
    """Buffer in metres, not degrees; the target file is never modified."""
    config = json.loads(config_path.read_text())
    mission_path = (config_path.parent / config["mission_path"]).resolve()
    mission = json.loads(mission_path.read_text())
    area_path = (mission_path.parent / mission["target"]["aoi_geometry_path"]).resolve()
    output = (mission_path.parent / mission["route"]["allowed_transit_geometry_path"]).resolve()
    if output == area_path:
        raise ValueError("Maneuvering geometry must not overwrite the coverage target")
    crs = rasterio.crs.CRS.from_string(mission["map"]["metric_planning_crs"])
    if not crs.is_projected or crs.linear_units_factor[1] != 1:
        raise ValueError("The maneuver buffer requires a projected CRS in metres")
    area = shape(transform_geom("EPSG:4326", crs, json.loads(area_path.read_text())["features"][0]["geometry"]))
    width = mission["route"]["permitted_transit_policy"]["maneuver_buffer_m"]
    if not np.isfinite(width) or width <= 0:
        raise ValueError("Declare a finite positive maneuver buffer")
    transit = area.buffer(width, quad_segs=32)
    save_json(output, {"type": "FeatureCollection", "features": [{"type": "Feature",
        "properties": {"name": "Case 1 provisional maneuvering area", "buffer_m": width,
                       "buffer_crs": crs.to_string(), "source_AOI_sha256": digest(area_path),
                       "status": "planar_permission_only_not_supported_bathymetry_or_safety_approval"},
        "geometry": transform_geom(crs, "EPSG:4326", mapping(transit))}]})
    print(f"Prepared {width:g} m metric maneuver buffer: {output}", flush=True)


def line_inventory(lines):
    return sorted(tuple(np.round(sorted(np.asarray(line).tolist()), 6).ravel()) for line in lines)


def nominal_gap_metrics(area, covered):
    """Projected geometric gaps, not the Task 1 surface-gap acceptance test."""
    gaps = area.difference(covered)
    components = [gaps] if gaps.geom_type == "Polygon" else gaps.geoms
    return {"nominal_uncovered_projected_area_m2": gaps.area,
            "largest_nominal_gap_projected_area_m2": max((g.area for g in components), default=0)}


def fill_polygon(ax, geom, origin, **kwargs):
    """Keep holes when shading the maneuver collar or uncovered target patches."""
    if geom.is_empty:
        return
    polygons = [geom] if geom.geom_type == "Polygon" else geom.geoms
    for polygon in polygons:
        if polygon.geom_type != "Polygon":
            continue
        polygon = orient(polygon, sign=1)
        paths = []
        for ring in [polygon.exterior, *polygon.interiors]:
            xy = np.asarray(ring.coords)-origin
            codes = [PlotPath.MOVETO]+[PlotPath.LINETO]*(len(xy)-2)+[PlotPath.CLOSEPOLY]
            paths.append(PlotPath(xy, codes))
        ax.add_patch(PathPatch(PlotPath.make_compound_path(*paths), **kwargs))


def plot_study(mission, area, transit, case, routes, baseline, comparison, out):
    origin = np.array(mission["evaluation"]["pilot_gate_map"]["plot_origin_east_north_m"])
    gate_pose = mission["route"]["entry_pose"]
    gate = np.array([gate_pose["easting_m"], gate_pose["northing_m"]])-origin
    mask = geometry_mask([mapping(area)], case.dem.shape, case.transform, invert=True)
    norm = Normalize(np.nanmin(case.dem[mask]), np.nanmax(case.dem[mask]))
    rgb = LightSource(315, 45).shade(case.dem, cmap=plt.get_cmap("viridis"), norm=norm,
        vert_exag=1, dx=case.transform.a, dy=abs(case.transform.e), blend_mode="soft")
    rgb[~mask, :3] = 1
    rgb[~mask, 3] = 0
    extent = [case.transform.c-origin[0], case.transform.c+case.dem.shape[1]*case.transform.a-origin[0],
              case.transform.f+case.dem.shape[0]*case.transform.e-origin[1], case.transform.f-origin[1]]
    bounds = np.array(transit.bounds)-np.tile(origin, 2)
    def base(ax):
        fill_polygon(ax, transit.difference(area), origin, facecolor="#f1f1f1", edgecolor="#bbbbbb",
                     linewidth=0, hatch="///", zorder=0)
        ax.imshow(rgb, extent=extent, origin="upper", zorder=1)
        for geom, color, style in [(area, "black", "-"), (transit, "#4d4d4d", "--")]:
            xy = np.asarray(geom.exterior.coords)-origin
            ax.plot(*xy.T, color=color, ls=style, lw=.8, zorder=4)
        ax.scatter(*gate, marker="*", s=115, facecolor="white", edgecolor="black", zorder=7)
        ax.set(xlim=(bounds[0]-2, bounds[2]+2), ylim=(bounds[1]-2, bounds[3]+2),
               xlabel="East [m]", ylabel="North [m]", aspect="equal")
        ax.xaxis.set_major_locator(MaxNLocator(6))
        ax.yaxis.set_major_locator(MaxNLocator(5))
    legend = [Line2D([], [], color="black", lw=.8, label="Coverage AOI"),
              Line2D([], [], color="#4d4d4d", ls="--", lw=.8, label="Permitted maneuver boundary"),
              Patch(facecolor="#f1f1f1", edgecolor="#bbbbbb", hatch="///", label="Exterior terrain unverified"),
              Line2D([], [], color="none", marker="*", markerfacecolor="white", markeredgecolor="black", label="Start / finish")]
    width = mission["route"]["permitted_transit_policy"]["maneuver_buffer_m"]
    fig, ax = plt.subplots(figsize=(10, 6.4), layout="constrained")
    base(ax)
    ax.annotate("Start / finish", gate, xytext=(-12, -20), textcoords="offset points", ha="right", fontsize=10)
    ax.set_title(f"Case 1 | Unchanged coverage AOI + {width:g} m maneuver allowance")
    fig.legend(handles=legend, loc="outside lower center", ncol=2, fontsize=9)
    fig.savefig(out/"case1_maneuvering_area.png", dpi=220)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6.3), layout="constrained", sharex=True, sharey=True)
    titles = {"global": "Global lawn mower", "adaptive": "Terrain-adaptive lawn mowers"}
    for ax, name in zip(axes, titles):
        base(ax)
        pieces, data, labels, covered, survey = routes[name]
        if name == "adaptive":
            from src.region_simplification_presentation import _internal_boundary_segments
            ax.add_collection(LineCollection(_internal_boundary_segments(labels, case.transform, *origin),
                                             colors="#ba3434", linewidths=.55, alpha=.8, zorder=2))
        for piece in pieces:
            xy = piece.curve.sample(.15)-origin
            ax.plot(*xy.T, color="#102c48", lw=.65, zorder=3)
        length = data["selected_construction"]["planar_length_m"]
        ax.set_title(f"{titles[name]}\n{length/1000:.2f} km in plan view | {data['survey_strip_count']} strips", fontsize=12)
    fig.suptitle("Case 1 | Survey lines reach their boundaries; turns may leave the AOI\nPlanar geometry only: exterior standoff and clearance unverified", fontsize=14)
    fig.legend(handles=legend, loc="outside lower center", ncol=4, fontsize=9)
    fig.savefig(out/"case1_boundary_routes_top.png", dpi=220)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10), layout="constrained", sharex=True, sharey=True)
    for column, name in enumerate(titles):
        for row in range(2):
            ax = axes[row, column]
            base(ax)
            if row == 0:
                old = json.loads((baseline/f"{name}_route.json").read_text())
                covered, _ = nominal_union(read_pieces(old), area, comparison["nominal_swath_width_m"], .15)
                label = "Before: 9 m survey setback"
            else:
                covered = routes[name][3]
                label = "After: no survey setback"
            fill_polygon(ax, area.difference(covered), origin, facecolor="#ed2525", edgecolor="none", zorder=3)
            ax.set_title(f"{titles[name]} | {label}\nNominal complete-route union: {covered.area/area.area:.3%}", fontsize=11)
    fig.suptitle("Red: gaps in the nominal flat-swath union\nAll connections included; not qualified multibeam coverage", fontsize=14)
    fig.legend(handles=legend[:3], loc="outside lower center", ncol=3, fontsize=9)
    fig.savefig(out/"case1_nominal_gaps_before_after.png", dpi=220)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--prepare-domain", action="store_true")
    args = parser.parse_args()
    config_path = args.config.resolve()
    if args.prepare_domain:
        prepare_domain(config_path)
        return
    config, mission, profile, geometry, area, case, provenance = load_inputs(config_path, allow_exterior=True)
    mission_path = (config_path.parent/config["mission_path"]).resolve()
    transit = transit_domain(mission, mission_path, area, allow_exterior=True)
    domain_path = (mission_path.parent/mission["route"]["allowed_transit_geometry_path"]).resolve()
    metadata = json.loads(domain_path.read_text())["features"][0]["properties"]
    source_path = (mission_path.parent/mission["target"]["aoi_geometry_path"]).resolve()
    width = mission["route"]["permitted_transit_policy"]["maneuver_buffer_m"]
    if (metadata["source_AOI_sha256"] != digest(source_path) or metadata["buffer_m"] != width
            or transit.hausdorff_distance(area.buffer(width, quad_segs=32)) > 1e-5):
        raise ValueError("Maneuvering polygon is stale; prepare it again")
    if config["search"]["outer_endpoint_setbacks_m"] != [0]:
        raise ValueError("This boundary study requires zero survey setback")
    baseline = (config_path.parent/config["turn_aware_refinement"]["baseline_directory"]).resolve()
    out = (config_path.parent/config["output_directory"]).resolve()
    if out == baseline:
        raise ValueError("Preserve the earlier comparison directory")
    out.mkdir(parents=True, exist_ok=True)
    gate_pose = mission["route"]["entry_pose"]
    gate = np.array([gate_pose["easting_m"], gate_pose["northing_m"]])
    tangent = np.array([np.sin(np.radians(gate_pose["heading_deg"])), np.cos(np.radians(gate_pose["heading_deg"]))])
    radius = profile["vehicle"]["nominal_planning_envelope"]["minimum_turn_radius_m"]
    factory = ConnectorFactory(transit, radius, config["connections"])
    swath = flat_swath(profile, mission)
    # No standoff guard is fabricated outside the DEM support. This factory
    # tests only horizontal motion permission and the declared turning radius.
    routes, rows = {}, []
    for name in ("global", "adaptive"):
        old_path = baseline/f"{name}_route.json"
        old = json.loads(old_path.read_text())
        provenance[str(old_path)] = digest(old_path)
        chosen = dict(old["selected_construction"])
        chosen["outer_endpoint_setback_m"] = 0
        blocks, absorptions, ownership, labels = build_blocks(case, area, chosen["heading_deg_from_east"],
            chosen["spacing_m"], chosen["phase_fraction"], 0, name == "adaptive", config["search"])
        source_lines = [line for _, _, lines in blocks for line in lines]
        endpoint_error = max(ownership[rid].boundary.distance(Point(xy))
                             for rid, _, lines in blocks for line in lines for xy in line)
        if endpoint_error > 1e-6:
            raise ValueError("Survey endpoints do not reach their owning boundaries")
        terrain_rows = {rid: {**row, "mean_slope_deg": float(np.degrees(np.nanmean(case.slope[labels == rid])))}
                        for rid, row in case.planning_rows.items() if np.any(labels == rid)}
        print(f"{name}: regenerated {len(source_lines)} boundary-reaching strips", flush=True)
        pieces, order, groups, ownership, labels, audit = refine(blocks, ownership, terrain_rows, labels.copy(),
            factory, gate, tangent, config["turn_aware_refinement"], name == "adaptive")
        if line_inventory(source_lines) != line_inventory([[p.curve.start, p.curve.end] for p in pieces if p.kind == "survey"]):
            raise ValueError("Ordering changed the regenerated survey inventory")
        check_step = config["connections"]["check_step_m"]
        checks = check_route(pieces, area, ownership, gate, tangent, radius, check_step, transit_area=transit)
        checks["maximum_survey_endpoint_distance_from_original_owner_boundary_m"] = endpoint_error
        covered, survey = nominal_union(pieces, area, swath["full_width_m"], .15)
        length = sum(p.curve.length for p in pieces)
        chosen.update(planar_length_m=length, nominal_flat_swath_union_fraction=covered.area/area.area,
                      refinement="boundary_regeneration_then_actual_turn_cost_ordering")
        data = {"design": name, "selected_construction": chosen, "planar_checks": checks,
                "length_by_kind_m": {kind: sum(p.curve.length for p in pieces if p.kind == kind) for kind in sorted({p.kind for p in pieces})},
                "nominal_flat_swath_survey_only_fraction": survey.area/area.area,
                "nominal_flat_swath_complete_fraction": covered.area/area.area,
                "nominal_gap_metrics": nominal_gap_metrics(area, covered),
                "target_projected_area_m2": area.area, "permitted_transit_area_m2": transit.area,
                "region_absorptions": absorptions, "turn_aware_audit": audit, "block_order": order,
                "survey_strip_count": len(source_lines), "block_count": len(groups),
                "pieces": [{"kind": p.kind, "region": p.region, "block": p.block, "curve": p.curve.parameters()} for p in pieces],
                "complete_3d_length_m": None, "complete_duration_h": None,
                "exterior_standoff_and_clearance": "unknown_unsupported_terrain",
                "qualified_coverage": "unknown_not_computed", "full_T1_acceptance": "unknown"}
        save_json(out/f"{name}_route.json", data)
        with rasterio.open(case.run_dir/"planning_regions.tif") as ds:
            raster_profile = ds.profile
        with rasterio.open(out/f"{name}_planning_regions.tif", "w", **raster_profile) as ds:
            ds.write(labels.astype(raster_profile["dtype"]), 1)
        routes[name] = pieces, data, labels, covered, survey
        for variant, result in [("before_inside_AOI", old), ("after_exterior_permission", data)]:
            rows.append({"design": name, "variant": variant, "survey_strips": result["survey_strip_count"],
                "planar_length_m": result["selected_construction"]["planar_length_m"],
                "survey_length_m": result["length_by_kind_m"]["survey"],
                "nominal_survey_union_pct": 100*result["nominal_flat_swath_survey_only_fraction"],
                "nominal_complete_union_pct": 100*result["nominal_flat_swath_complete_fraction"],
                "outside_AOI_length_m": result["planar_checks"]["outside_AOI_length_m"],
                "minimum_turn_radius_m": result["planar_checks"]["minimum_horizontal_radius_m"]})
        print(f"{name}: {length:.1f} m, nominal union {covered.area/area.area:.2%}; exterior 3-D unassessed", flush=True)
    comparison = {"status": "nominal_flat_swath_planar_comparison_not_task_acceptance",
                  "nominal_swath_width_m": swath["full_width_m"], "maneuver_buffer_m": width, "rows": rows,
                  "full_3d_duration": "unknown_for_new_routes_do_not_substitute_planar_length_over_speed",
                  "limitations": "No exterior terrain inferred. No sonar ray tracing, installed hull clearance or qualified coverage computed."}
    save_json(out/"comparison.json", comparison)
    with (out/"comparison.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    plot_study(mission, area, transit, case, routes, baseline, comparison, out)
    pose_path = (mission_path.parent/mission["evaluation"]["initial_pose_resolution"]["result_path"]).resolve()
    provenance[str(pose_path)] = digest(pose_path)
    for name in ("case1_boundary_routes.py", "case1_route_geometry.py", "case1_turn_aware.py", "case1_route_report.py"):
        path = Path(__file__).with_name(name)
        provenance[str(path)] = digest(path)
    save_json(out/"manifest.json", {"study_id": config["study_id"], "input_hashes": provenance, "config": config,
        "mission": mission, "nominal_flat_swath": swath, "target_AOI_unchanged": True,
        "status": "closed_planar_routes_only_exterior_3d_and_full_T1_unknown"})
    print(f"Saved boundary comparison to {out}", flush=True)


if __name__ == "__main__":
    main()
