"""Evaluate and display the closed planar pilot without implying T1 acceptance.

The 3-D reference uses the already agreed first-hit, pitch-only pose solver.
Failed samples remain missing, and block a complete 3-D length/time verdict.
No camera-quality score is substituted for the multibeam product requirements.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

from case1_route_geometry import load_inputs, digest, save_json, nominal_union, Piece
from resolve_case1_initial_pose import Terrain, solve_pose
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LightSource, Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import rasterio
from rasterio.features import geometry_mask
from shapely.geometry import mapping


class LocalTerrain(Terrain):
    """Identical disk OLS to the initial resolver, but visit only nearby cells."""

    def normal(self, xy, radius, minimum):
        col, row = (~self.affine) * tuple(xy)
        dx, dy = radius/self.affine.a+2, radius/abs(self.affine.e)+2
        r = slice(max(0, int(row-dy)), min(self.z.shape[0], int(row+dy)+1))
        c = slice(max(0, int(col-dx)), min(self.z.shape[1], int(col+dx)+1))
        xs, ys, zs = self.x[r, c], self.y[r, c], self.z[r, c]
        disk = (xs-xy[0])**2+(ys-xy[1])**2 <= radius**2
        valid = disk & self.valid[r, c]
        if valid.sum() < minimum:
            raise ValueError("Insufficient valid plane-fit samples")
        design = np.column_stack((xs[valid]-xy[0], ys[valid]-xy[1], np.ones(valid.sum())))
        fit, _, rank, _ = np.linalg.lstsq(design, zs[valid], rcond=None)
        if rank != 3:
            raise ValueError("Plane-fit samples are collinear")
        normal = np.array([fit[0], fit[1], -1.0])
        return normal/np.linalg.norm(normal), {
            "sample_count": int(valid.sum()), "available_sample_fraction": float(valid.sum()/disk.sum()),
            "fit_rms_m": float(np.sqrt(np.mean((design@fit-zs[valid])**2))),
            "design_condition_number": float(np.linalg.cond(design)),
            "east_north_gradient": fit[:2].tolist()}


def read_pieces(data):
    from src.route_curves import CurvePart
    from src.fermat_connectors import FermatTurn
    result = []
    for item in data["pieces"]:
        value = item["curve"]
        start, end = np.array(value["start"]), np.array(value["end"])
        if value["type"] == "mirrored_fermat":
            curve = FermatTurn(start, end, value["heading_rad"], value["turn_rad"])
        elif value["type"] == "straight":
            curve = CurvePart(start, end)
        else:
            raise ValueError("Unexpected route primitive")
        result.append(Piece(item["kind"], item["region"], item["block"], curve))
    return result


def sample_pieces(pieces, step):
    arrays, angles, types = [], [], []
    for piece in pieces:
        points = piece.curve.sample(step)
        if hasattr(piece.curve, "heading"):
            heading = piece.curve.heading(np.linspace(0, 1, len(points)))
        else:
            delta = piece.curve.end-piece.curve.start
            heading = np.full(len(points), np.arctan2(delta[1], delta[0]))
        start = 0 if not arrays else 1
        arrays.append(points[start:])
        angles.append(heading[start:])
        types.extend([piece.kind]*len(points[start:]))
    return np.vstack(arrays), np.concatenate(angles), np.array(types)


def evaluate_poses(name, pieces, terrain, mission, profile, geometry, config, out):
    xy, angle, kinds = sample_pieces(pieces, config["evaluation"]["pose_sample_step_m"])
    count = len(xy)
    z, beta, incidence, altitude = [np.full(count, np.nan) for _ in range(4)]
    failures = []
    limits = profile["mounting"]["nominal_pose_model"]["payload_tilt"]["limits_deg"]
    radius = geometry["terrain_normal"]["radius_m"]
    pose = mission["route"]["entry_pose"].copy()
    for i, (point, heading) in enumerate(zip(xy, angle)):
        pose.update(easting_m=point[0], northing_m=point[1], heading_deg=float((90-np.degrees(heading)) % 360))
        try:
            result = solve_pose(terrain, pose, geometry, mission["survey"]["nominal_offset_m"], limits, radius)
            z[i] = result["body_reference_world_enu_m"][2]
            beta[i] = result["initial_lass_tilt_deg"]
            incidence[i] = result["residual_plane_incidence_deg"]
            altitude[i] = result["sensor_vertical_altitude_m"]
        except ValueError as exc:
            failures.append({"sample": i, "east_m": float(point[0]), "north_m": float(point[1]), "reason": str(exc)})
        if i % 2000 == 0:
            print(f"{name}: pose {i}/{count}, unresolved {len(failures)}", flush=True)
    horizontal = np.linalg.norm(np.diff(xy, axis=0), axis=1)
    dz = np.diff(z)
    ds = np.sqrt(horizontal**2+dz**2)
    valid_edges = np.isfinite(ds)
    weights = np.r_[horizontal[0]/2, (horizontal[:-1]+horizontal[1:])/2, horizontal[-1]/2]
    good = np.isfinite(z)
    def weighted_percentile(values, p):
        ok = np.isfinite(values)
        order = np.argsort(values[ok])
        return float(np.interp(p*np.sum(weights[ok]), np.cumsum(weights[ok][order]), values[ok][order]))
    metrics = {"pose_sample_count": count, "unresolved_pose_samples": len(failures),
               "resolved_horizontal_length_fraction": float(np.sum(horizontal[valid_edges])/np.sum(horizontal)),
               "complete_3d_length_m": None if failures else float(ds.sum()),
               "complete_duration_h": None if failures else float(ds.sum()/mission["survey"]["nominal_speed_mps"]/3600),
               "resolved_segments_only_3d_length_m": float(np.nansum(ds)),
               "resolved_segments_only_vertical_travel_m": float(np.nansum(np.abs(dz))),
               "resolved_pitch_alignment_incidence_p95_deg": weighted_percentile(incidence, .95),
               "resolved_sensor_vertical_altitude_min_m": float(np.nanmin(altitude)),
               "full_hull_clearance": "unknown", "pose_scope": "sampled_ideal_reference_not_dynamic_tracking",
               "numerical_step_m": config["evaluation"]["pose_sample_step_m"]}
    rate = {"status": "not_evaluated_incomplete_reference"}
    if not failures:
        time = np.r_[0, np.cumsum(ds)]/mission["survey"]["nominal_speed_mps"]
        rate = rate_study(time, beta, geometry, profile, mission)
    else:
        time = np.full(count, np.nan)
    with (out/f"{name}_reference_samples.csv").open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(["east_m", "north_m", "virtual_reference_elevation_m", "heading_cw_from_north_deg",
                         "ideal_lass_tilt_deg", "plane_incidence_deg", "vertical_altitude_m", "time_s", "kind", "pose_resolved"])
        for i in range(count):
            writer.writerow([xy[i, 0], xy[i, 1], z[i], (90-np.degrees(angle[i])) % 360, beta[i],
                             incidence[i], altitude[i], time[i], kinds[i], bool(good[i])])
    save_json(out/f"{name}_pose_diagnostics.json", {"metrics": metrics, "failures": failures, "rate_study": rate,
                                                  "source_route_sha256": digest(out/f"{name}_route.json")})
    return xy, z, beta, metrics


def rate_study(time, beta, geometry, profile, mission):
    """State carries through all links; no actuator reset or shortened mission."""
    settings = profile["mounting"]["nominal_pose_model"]["payload_tilt"]
    values = []
    for dt in [geometry["time_discretization"]["integration_step_s"], geometry["time_discretization"]["convergence_check_step_s"]]:
        grid = np.r_[np.arange(0, time[-1], dt), time[-1]]
        command = np.interp(grid, time, beta)
        for rate in settings["sensitivity_tilt_rates_deg_s"]:
            achieved = np.empty_like(command)
            achieved[0] = mission["route"]["entry_payload_tilt_deg"]
            for i in range(1, len(grid)):
                maximum_change = rate*(grid[i]-grid[i-1])
                achieved[i] = achieved[i-1]+np.clip(command[i]-achieved[i-1], -maximum_change, maximum_change)
            lag = np.abs(achieved-command)
            values.append({"integration_dt_s": dt, "rate_deg_s": rate,
                           "max_articulation_lag_deg": float(lag.max()), "p95_articulation_lag_deg": float(np.percentile(lag, 95)),
                           "time_fraction_above_2deg_lag": float(np.average(lag[1:] > 2, weights=np.diff(grid))),
                           "finish_articulation_deg": float(achieved[-1])})
    return {"status": "slew_limited_articulation_replay_only", "cases": values,
            "limitations": "No claimed achieved sonar coverage/standoff; these require recomputing ray intersections at the achieved angle. No tracking-bias sweep or body dynamics is simulated."}


def plot_results(config, mission, area, case, routes, out):
    origin = np.array(mission["evaluation"]["pilot_gate_map"]["plot_origin_east_north_m"])
    gate = np.array([mission["route"]["entry_pose"]["easting_m"], mission["route"]["entry_pose"]["northing_m"]])-origin
    rr, cc = np.indices(case.dem.shape)
    x = case.transform.c+(cc+.5)*case.transform.a
    y = case.transform.f+(rr+.5)*case.transform.e
    mask = geometry_mask([mapping(area)], case.dem.shape, case.transform, invert=True)
    terrain = np.where(mask, case.dem, np.nan)
    norm = Normalize(np.nanmin(terrain), np.nanmax(terrain))
    rgb = LightSource(azdeg=315, altdeg=45).shade(case.dem, cmap=plt.get_cmap("viridis"),
        norm=norm, vert_exag=1.0, dx=case.transform.a, dy=abs(case.transform.e), blend_mode="soft")
    rgb[~mask, :3] = 1
    extent = [case.transform.c-origin[0], case.transform.c+case.dem.shape[1]*case.transform.a-origin[0],
              case.transform.f+case.dem.shape[0]*case.transform.e-origin[1], case.transform.f-origin[1]]
    bounds = area.bounds
    names = {"global": "Global lawn mower", "adaptive": "Terrain-adaptive lawn mowers"}
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.2), layout="constrained", sharex=True, sharey=True)
    for ax, name in zip(axes, ["global", "adaptive"]):
        pieces, data, xy, z, beta, metrics = routes[name]
        ax.imshow(rgb, extent=extent, origin="upper")
        if name == "adaptive":
            from src.region_simplification_presentation import _internal_boundary_segments
            with rasterio.open(out/f"{name}_planning_regions.tif") as ds:
                labels = ds.read(1)
            segments = _internal_boundary_segments(labels, case.transform, *origin)
            ax.add_collection(LineCollection(segments, colors="#b84038", linewidths=.65, alpha=.8))
        for p in pieces:
            points = p.curve.sample(.15)-origin
            ax.plot(points[:, 0], points[:, 1], color="#102c48", lw=.65, alpha=.92)
        boundary = np.asarray(area.exterior.coords)-origin
        ax.plot(boundary[:, 0], boundary[:, 1], color="black", lw=.8)
        ax.scatter(*gate, marker="*", s=130, facecolor="white", edgecolor="black", zorder=10)
        ax.annotate("Start / finish", gate, xytext=(-15, -20), textcoords="offset points", fontsize=9,
                    ha="right", bbox={"facecolor": "white", "alpha": .85, "edgecolor": "none", "pad": 2})
        if metrics["unresolved_pose_samples"]:
            bad = ~np.isfinite(z)
            ax.scatter(xy[bad, 0]-origin[0], xy[bad, 1]-origin[1], s=8, color="#d62828", zorder=7)
        if (out/f"{name}_causal_reference.csv").exists():
            samples = np.genfromtxt(out/f"{name}_causal_reference.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
            bad = ~np.isfinite(samples["first_hit_range_m"]) | (np.abs(samples["first_hit_range_m"]-mission["survey"]["nominal_offset_m"]) > mission["survey"]["offset_tracking_tolerance_m"])
            ax.scatter(samples["east_m"][bad]-origin[0], samples["north_m"][bad]-origin[1], marker="x", s=22, color="#e22121", zorder=8)
        length = data["selected_construction"]["planar_length_m"]
        ax.set_title(f"{names[name]}\n{length/1000:.2f} km in plan view; {data['survey_strip_count']} survey strips", fontsize=13)
        ax.set_xlim(bounds[0]-origin[0]-2, bounds[2]-origin[0]+2)
        ax.set_ylim(bounds[1]-origin[1]-2, bounds[3]-origin[1]+2)
        ax.set_aspect("equal")
        ax.set_xlabel("East [m]")
        ax.xaxis.set_major_locator(MaxNLocator(6))
    axes[0].set_ylabel("North [m]")
    failures = sum(routes[n][-1].get("sampled_standoff_tolerance_exceedance_count", 0) for n in routes)
    check_text = ("Red crosses: sampled standoff violations" if failures else "No standoff violations at checked samples; full mapping acceptance unassessed")
    fig.suptitle("Case 1 | Turn-aware closed routes with all connections\n"+check_text, fontsize=15)
    fig.savefig(out/"case1_closed_routes_top.png", dpi=210)
    plt.close(fig)

    # Self-contained HTML retains the actual 3-D reference samples and does not
    # require an internet connection or an externally hosted plotting library.
    import plotly.graph_objects as go
    for name in ["global", "adaptive"]:
        pieces, data, xy, z, beta, metrics = routes[name]
        figure = go.Figure(go.Surface(x=x-origin[0], y=y-origin[1], z=terrain,
                                     colorscale="Viridis", showscale=False, opacity=1))
        figure.add_trace(go.Scatter3d(x=xy[:, 0]-origin[0], y=xy[:, 1]-origin[1], z=z,
                                     mode="lines", line={"color": "#c21d30", "width": 3}, name="Complete reference route"))
        figure.add_trace(go.Scatter3d(x=[gate[0]], y=[gate[1]], z=[mission["route"]["entry_pose"]["elevation_m"]],
                                     mode="markers", marker={"color": "black", "size": 5}, name="Start / finish"))
        figure.update_layout(title=names[name]+" | Preliminary kinematic reference, not an executable mission",
                             scene={"xaxis_title": "East [m]", "yaxis_title": "North [m]", "zaxis_title": "Elevation [m]",
                                    "aspectmode": "data"}, margin={"l": 0, "r": 0, "b": 0, "t": 65})
        figure.write_html(out/f"{name}_route_3d.html", include_plotlyjs=True)

    fig = plt.figure(figsize=(14, 6.8))
    fig.subplots_adjust(left=.01, right=.96, bottom=.08, top=.85, wspace=.12)
    for index, name in enumerate(["global", "adaptive"], 1):
        pieces, data, xy, z, beta, metrics = routes[name]
        ax = fig.add_subplot(1, 2, index, projection="3d", computed_zorder=False)
        ax.plot_surface(x-origin[0], y-origin[1], terrain, facecolors=rgb, rstride=2, cstride=2,
                        linewidth=0, antialiased=True, shade=False, zorder=1)
        # Matplotlib otherwise sorts an entire long polyline behind an entire
        # surface. This PNG is an explicit route overlay; the HTML provides
        # depth-buffered, rotatable geometry with actual visual occlusion.
        ax.plot(xy[:, 0]-origin[0], xy[:, 1]-origin[1], z, color="#c12032", lw=.65, zorder=3)
        ax.scatter(gate[0], gate[1], mission["route"]["entry_pose"]["elevation_m"], marker="*", color="black", s=35, zorder=4)
        ax.view_init(elev=55, azim=-70)
        ax.set_xlim(bounds[0]-origin[0], bounds[2]-origin[0])
        ax.set_ylim(bounds[1]-origin[1], bounds[3]-origin[1])
        ax.set_box_aspect((bounds[2]-bounds[0], bounds[3]-bounds[1], 30), zoom=.9)
        ax.set_xlabel("East [m]", labelpad=8)
        ax.set_ylabel("North [m]", labelpad=8)
        ax.set_zlabel("Elevation [m]", labelpad=12)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.zaxis.set_major_locator(MaxNLocator(3))
        ax.set_title(names[name], pad=3)
    fig.suptitle("3-D route overlays | Visibility-aware 3 m standoff reference", fontsize=15)
    fig.savefig(out/"case1_closed_routes_3d.png", dpi=200)
    plt.close(fig)

    # A separate diagnostic avoids confusing a nominal swath buffer with
    # measured coverage or hiding its remaining boundary gaps under the route.
    manifest = json.loads((out/"manifest.json").read_text())
    swath = manifest["nominal_flat_swath"]["full_width_m"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.8), layout="constrained", sharex=True, sharey=True)
    for ax, name in zip(axes, ["global", "adaptive"]):
        pieces, data, *_ = routes[name]
        ax.imshow(rgb, extent=extent, origin="upper", alpha=.5)
        covered, _ = nominal_union(pieces, area, swath, .25)
        gaps = area.difference(covered)
        parts = [gaps] if gaps.geom_type == "Polygon" else gaps.geoms
        from matplotlib.path import Path as MplPath
        from matplotlib.patches import PathPatch
        from shapely.geometry.polygon import orient
        for polygon in parts:
            polygon = orient(polygon)
            vertices, codes = [], []
            for ring in [polygon.exterior, *polygon.interiors]:
                v = np.asarray(ring.coords)-origin
                vertices.extend(v)
                codes.extend([MplPath.MOVETO]+[MplPath.LINETO]*(len(v)-2)+[MplPath.CLOSEPOLY])
            ax.add_patch(PathPatch(MplPath(vertices, codes), facecolor="#e53935", edgecolor="none", alpha=.8))
        ax.set_title(f"{names[name]}\nNominal flat-swath union: {100*covered.area/area.area:.1f}%")
        ax.set_xlim(bounds[0]-origin[0]-2, bounds[2]-origin[0]+2)
        ax.set_ylim(bounds[1]-origin[1]-2, bounds[3]-origin[1]+2)
        ax.set_aspect("equal")
        ax.set_xlabel("East [m]")
    axes[0].set_ylabel("North [m]")
    fig.suptitle("Red: outside the nominal flat swath | NOT qualified multibeam coverage", fontsize=15)
    fig.savefig(out/"case1_nominal_swath_gaps.png", dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1]/"missions/case1_t1_route_study.json")
    parser.add_argument("--reuse-poses", action="store_true")
    parser.add_argument("--causal-poses", action="store_true")
    args = parser.parse_args()
    config_path = args.config.resolve()
    config, mission, profile, geometry, area, case, provenance = load_inputs(config_path)
    out = (config_path.parent/config["output_directory"]).resolve()
    manifest = json.loads((out/"manifest.json").read_text())
    if manifest["input_hashes"][str(config_path)] != digest(config_path):
        raise ValueError("Route generation used different settings")
    with rasterio.open(mission["map"]["analysis_dem_path"]) as ds:
        dem = ds.read(1, masked=True).filled(np.nan)
    support = case.aoi_mask & geometry_mask([mapping(area)], dem.shape, case.transform, invert=True)
    terrain = LocalTerrain(dem, case.transform, support, area)
    routes, summary = {}, {}
    for name in ["global", "adaptive"]:
        data = json.loads((out/f"{name}_route.json").read_text())
        pieces = read_pieces(data)
        if args.causal_poses:
            diagnostic = json.loads((out/f"{name}_causal_diagnostics.json").read_text())
            if diagnostic["route_sha256"] != digest(out/f"{name}_route.json"):
                raise ValueError("Causal reference belongs to another route")
            samples = np.genfromtxt(out/f"{name}_causal_reference.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
            xy = np.column_stack((samples["east_m"], samples["north_m"]))
            z, beta = samples["virtual_reference_elevation_m"], samples["achieved_lass_tilt_deg"]
            m = diagnostic["metrics"]
            metrics = {**m, "pose_sample_count": len(z), "unresolved_pose_samples": 0,
                       "complete_3d_length_m": m["complete_3d_reference_length_m"],
                       "pose_scope": "offline_visibility_preview_rate_bounded_kinematic_reference_not_vehicle_simulation"}
        elif args.reuse_poses:
            diagnostic = json.loads((out/f"{name}_pose_diagnostics.json").read_text())
            if diagnostic["source_route_sha256"] != digest(out/f"{name}_route.json"):
                raise ValueError("Pose cache refers to a different route")
            samples = np.genfromtxt(out/f"{name}_reference_samples.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
            xy = np.column_stack((samples["east_m"], samples["north_m"]))
            z, beta = samples["virtual_reference_elevation_m"], samples["ideal_lass_tilt_deg"]
            metrics = diagnostic["metrics"]
        else:
            xy, z, beta, metrics = evaluate_poses(name, pieces, terrain, mission, profile, geometry, config, out)
        routes[name] = pieces, data, xy, z, beta, metrics
        length = data["selected_construction"]["planar_length_m"]
        summary[name] = {**metrics, "planar_length_m": length,
                         "planar_time_lower_bound_h": length/mission["survey"]["nominal_speed_mps"]/3600,
                         "survey_planar_length_m": data["length_by_kind_m"]["survey"],
                         "connection_planar_length_m": length-data["length_by_kind_m"]["survey"],
                         "nominal_flat_swath_union_fraction": data["nominal_flat_swath_complete_fraction"],
                         "nominal_flat_swath_survey_only_fraction": data["nominal_flat_swath_survey_only_fraction"],
                         "minimum_horizontal_radius_m": data["planar_checks"]["minimum_horizontal_radius_m"],
                         "full_T1_acceptance": metrics.get("full_T1_acceptance", "unknown")}
    save_json(out/"comparison.json", {"metrics": summary, "evaluation_script_sha256": digest(Path(__file__)),
                                     "scope": "complete_planar_paths_and_sampled_ideal_pose_geometry_not_executable_missions"})
    with (out/"comparison.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=["design", *summary["global"]])
        writer.writeheader()
        for name, value in summary.items():
            writer.writerow({"design": name, **value})
    plot_results(config, mission, area, case, routes, out)
    write_summary(out, summary, config, manifest)
    if "turn_aware_refinement" in config:
        before_after(out, summary, config, config_path)
    convergence_report(out, summary, geometry)
    print(json.dumps(summary, indent=2), flush=True)


def write_summary(out, summary, config, manifest):
    rows = []
    fields = [
        ("Plan-view route [km]", "planar_length_m", .001, 2),
        ("3-D reference route [km]", "complete_3d_length_m", .001, 2),
        ("Complete reference time [h]", "complete_duration_h", 1, 2),
        ("Survey strips, plan view [km]", "survey_planar_length_m", .001, 2),
        ("All connections, plan view [km]", "connection_planar_length_m", .001, 2),
        ("Absolute vertical travel [m]", "absolute_vertical_travel_m", 1, 0),
        ("Nominal flat-swath union [%]", "nominal_flat_swath_union_fraction", 100, 1),
        ("Minimum horizontal radius [m]", "minimum_horizontal_radius_m", 1, 2),
        ("Standoff checks failed / unresolved", "sampled_standoff_tolerance_exceedance_count", 1, 0),
    ]
    for label, key, factor, decimals in fields:
        values = []
        for name in ["global", "adaptive"]:
            v = summary[name].get(key)
            values.append("Unassessed" if v is None else f"{v*factor:.{decimals}f}")
        rows.append([label, *values])
    rows.append(["Full T1 acceptance", *["Not passed" if str(summary[n].get("full_T1_acceptance", "")).startswith("not_passed") else "Unassessed"
                                           for n in ["global", "adaptive"]]])
    fig, ax = plt.subplots(figsize=(10.5, 5.4), layout="constrained")
    ax.axis("off")
    table = ax.table(cellText=rows, colLabels=["Preliminary metric", "Global", "Adaptive"],
                     cellLoc="left", colWidths=[.56, .22, .22], bbox=[0, .13, 1, .78])
    table.auto_set_font_size(False)
    table.set_fontsize(11)
    for (r, c), cell in table.get_celld().items():
        cell.set_edgecolor("#dddddd")
        if r == 0:
            cell.set_facecolor("#173d52")
            cell.set_text_props(color="white", weight="bold")
        elif r % 2:
            cell.set_facecolor("#f1f5f5")
    ax.set_title("Case 1 | Complete-route comparison", fontsize=16)
    ax.text(0, .04, "Same gate, full AOI, 0.20 m/s, 3 m commanded range, 2 m minimum turn radius.\n"
            "Nominal swath is a flat-bottom screening proxy, not qualified multibeam coverage.", transform=ax.transAxes, fontsize=10)
    fig.savefig(out/"case1_comparison_table.png", dpi=200)
    plt.close(fig)
    lines = ["CASE 1: TURN-AWARE COMPLETE-ROUTE GEOMETRIC STUDY", "", "RESULTS"]
    lines += [f"{row[0]}: global {row[1]}; adaptive {row[2]}" for row in rows]
    lines += ["", "INTERPRETATION",
              "These are complete closed geometric candidates, not accepted or executable missions.",
              "The regional candidate is not automatically better: creating many independent patterns introduces turning/transfer overhead even after refinement.",
              "The candidate search is a finite deterministic heuristic, not a global optimum or a fair demonstration that every terrain-adaptive design loses.",
              "This refinement holds every original survey line fixed. It minimizes actual feasible planar connection cost on a finite local-search graph, including the common gate; it does not claim a constrained T1 optimum.",
              "Survey-only nominal union is unchanged. Complete nominal union can decrease when unnecessary connection loops disappear: incidental repeated transit coverage is not a reliable way to design the survey.",
              "Remaining construction work includes boundary coverage and sensor-aware heading/spacing search against an actual acoustic model.",
              "", "MODELS AND LIMITS",
              "Existing Case 1 segmentation is reused; its original policy spacing/heights are NOT imported into this multibeam experiment.",
              "Plot axes are relative to East 562600 m, North 4030400 m in EPSG:32610. The 3-D PNG draws the route on top of the surface for legibility; use the interactive HTML for depth-buffered visual occlusion.",
              "Spacing, phase, global heading and endpoint setback are frozen to the previous selected candidates. Their earlier finite search is archived; this run does not repeat or retune it.",
              "Fragments belonging to each original operational region are sequenced together. Additional adjacent-group merging requires the same class, pairwise heading difference <=20 deg, pairwise mean-slope difference <=5 deg, and a complete-route saving >=1 m. Original survey lines and terrain segmentation are preserved. These are explicit provisional planning-group guards, not sensor specifications.",
              "All connections use the project's mirrored Fermat curves. Every surveyed straight segment stays in its assigned operational region; connections may cross regions.",
              "Sensor-view guard = 3 m standoff + one DEM-cell diagonal + numerical curve guard. This conservative restriction is not a reduced target and is not hull clearance.",
              "No earlier camera spiral or inward-facing sideways orbit is assumed. Knoll-specific T1 motions need a compatible heading/acquisition model.",
              "The original instantaneous tilt fixed-point solver did not converge at numerous samples in the archived first attempt; no silent interpolation was used.",
              "The new reference uses an offline preview tilt schedule and ideal heave at 0.20 m/s 3-D speed. The original 2 deg/s slew limit and start/finish pose are retained. No tilt reset or free dwell is inserted.",
              "Visibility bounds use corner gradients of all nearby supported bilinear cells, expanded for heading changes between stations. They enforce strictly decreasing ray-minus-terrain height, a sufficient condition that the constructed 3 m endpoint is the first hit. Forward/backward reachable tilt intervals anticipate restrictive terrain and the final pose. Bounds are conservative, not optimal sensor alignment.",
              "A necessary point-height screen also keeps the virtual reference at least 1 m vertically above the local bottom, reusing the agreed clearance value. This is not the required shortest-distance check of a swept full hull and payload; that remains unassessed.",
              "Independent piecewise-quadratic first-hit checks remain active. A 1e-5 m root-bracketing allowance addresses endpoint roundoff without hiding earlier hits. Check the exported error and violation counts; these are nominal geometry results, not operational guarantees.",
              "The historical causal_reference filenames are retained for compatibility, but the new schedule uses offline map preview. Deviation from the unconstrained normal preference is not actuator tracking error.",
              "This is not the stored temporal-clamp frozen-route sensitivity protocol, closed-loop vehicle simulation, or a demonstrated tracking capability.",
              "First-hit checks are sampled; complete sonar beams/pings, footprint geometry on terrain, product-scale sampling, uncertainty and qualified area/gaps are not yet evaluated.",
              "Acquisition remains specified ON throughout, but nominal connection swath credit is not qualified observation credit.",
              "The 0.5 m DEM cannot validate the 5 cm product or 0.01 m2 gap limit. Full hull/payload clearance, operational limits and calibrated lever arms remain unknown.",
              "", "REPRODUCTION",
              "Use the project Python environment with docs/scripts/case1_turn_aware.py, then case1_causal_reference.py, then case1_route_report.py --causal-poses. The original case1_route_geometry.py reproduces the earlier finite construction, not the refinement.",
              "All scripts accept --config; the standalone settings file is docs/missions/case1_t1_route_study.json. Pinned map/profile/source hashes are in manifest.json.",
              "No main-repository implementation, vehicle profile, agreed mission input or manuscript was overwritten."]
    (out/"READ_ME.txt").write_text("\n".join(lines)+"\n")


def before_after(out, summary, config, config_path):
    baseline = (config_path.parent/config["turn_aware_refinement"]["baseline_directory"]).resolve()
    previous = json.loads((baseline/"comparison.json").read_text())["metrics"]
    rows, audit = [], {}
    fields = [("3-D reference length [km]", "complete_3d_length_m", .001, 2),
              ("Complete reference time [h]", "complete_duration_h", 1, 2),
              ("Plan-view connections [km]", "connection_planar_length_m", .001, 2),
              ("Survey-only nominal union [%]", "nominal_flat_swath_survey_only_fraction", 100, 1),
              ("All-path nominal union [%]", "nominal_flat_swath_union_fraction", 100, 1),
              ("Failed/unresolved standoff samples", "sampled_standoff_tolerance_exceedance_count", 1, 0)]
    for label, key, factor, decimals in fields:
        values = [previous["global"][key], summary["global"][key], previous["adaptive"][key], summary["adaptive"][key]]
        rows.append([label, *[f"{v*factor:.{decimals}f}" for v in values]])
    for name in ("global", "adaptive"):
        data = json.loads((out/f"{name}_route.json").read_text())
        old = json.loads((baseline/f"{name}_route.json").read_text())
        audit[name] = {"before": previous[name], "after": summary[name],
                       "previous_sweep_blocks": old["block_count"], "new_operational_groups": data["block_count"],
                       "additional_adjacent_group_merges": sum(v["operation"] == "compatible_adjacent_operational_group_merge" for v in data["turn_aware_audit"]),
                       "planar_length_reduction_fraction": 1-summary[name]["planar_length_m"]/previous[name]["planar_length_m"],
                       "duration_reduction_fraction": 1-summary[name]["complete_duration_h"]/previous[name]["complete_duration_h"]}
    save_json(out/"before_after_comparison.json", audit)
    fig, ax = plt.subplots(figsize=(12, 4.7), layout="constrained")
    ax.axis("off")
    table = ax.table(cellText=rows, colLabels=["Metric", "Global before", "Global after", "Regional before", "Regional after"],
                     colWidths=[.40, .15, .15, .15, .15], cellLoc="center", bbox=[0, .2, 1, .67])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    for (r, c), cell in table.get_celld().items():
        cell.set_edgecolor("#dddddd")
        if r == 0:
            cell.set_facecolor("#173d52")
            cell.set_text_props(color="white", weight="bold")
        elif r % 2:
            cell.set_facecolor("#f1f5f5")
    ax.set_title("Case 1 | Before / after turn-aware connections and visibility repair", fontsize=15)
    ax.text(0, .055, "Same survey lines, gate, speed, standoff and turning-radius limit.\n"
            "Nominal union is not qualified multibeam coverage. Neither candidate has full Task 1 acceptance.", transform=ax.transAxes, fontsize=10)
    fig.savefig(out/"case1_before_after_table.png", dpi=200)
    plt.close(fig)


def convergence_report(out, summary, geometry):
    step = geometry["time_discretization"]["convergence_check_step_s"]
    paths = [out/f"{name}_causal_diagnostics_dt{step:g}.json" for name in ("global", "adaptive")]
    if not all(path.exists() for path in paths):
        return
    result = {"nominal_step_s": geometry["time_discretization"]["integration_step_s"],
              "refined_step_s": step, "scope": "time_discretization_of_same_fixed_lookup_and_preview_schedule_not_full_spatial_or_acoustic_convergence"}
    for name, path in zip(("global", "adaptive"), paths):
        record = json.loads(path.read_text())
        nominal_record = json.loads((out/f"{name}_causal_diagnostics.json").read_text())
        if (record["route_sha256"] != digest(out/f"{name}_route.json")
                or record["script_sha256"] != nominal_record["script_sha256"]
                or record["visibility_script_sha256"] != nominal_record["visibility_script_sha256"]
                or record["input_hashes"] != nominal_record["input_hashes"]):
            raise ValueError("Convergence run does not use the same route, model and inputs")
        refined, nominal = record["metrics"], summary[name]
        result[name] = {"duration_difference_s": (refined["complete_duration_h"]-nominal["complete_duration_h"])*3600,
                        "duration_relative_difference": refined["complete_duration_h"]/nominal["complete_duration_h"]-1,
                        "length_difference_m": refined["complete_3d_reference_length_m"]-nominal["complete_3d_reference_length_m"],
                        "refined_standoff_failure_count": refined["sampled_standoff_tolerance_exceedance_count"],
                        "refined_maximum_tilt_rate_deg_s": refined["maximum_modeled_tilt_rate_deg_s"],
                        "refined_finish_height_error_m": refined["finish_reference_height_error_m"],
                        "refined_finish_tilt_error_deg": refined["finish_lass_tilt_error_deg"]}
    save_json(out/"time_step_comparison.json", result)


if __name__ == "__main__":
    main()
