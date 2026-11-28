"""Closed Case 1 geometric candidates, reusing the project's Fermat primitives.

This adapter does not overwrite the terrain analysis or pretend that the older
camera evaluator implements the Task 1 multibeam contract. Its planar screening
metric is deliberately named nominal_flat_swath_union throughout the exports.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lass_plot_cache"))
import numpy as np
import rasterio
from rasterio.warp import transform_geom
from shapely.geometry import LineString, Point, Polygon, shape
from shapely.ops import unary_union


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def transit_domain(mission, mission_path, area, *, allow_exterior=False):
    """Motion permission does not extend the terrain-support or coverage masks.

    Existing 3-D evaluators are deliberately opt-out: they must not use the
    extrapolated raster frame merely because a wider motion polygon exists.
    """
    path = (mission_path.parent / mission["route"]["allowed_transit_geometry_path"]).resolve()
    transit = shape(transform_geom("EPSG:4326", mission["map"]["metric_planning_crs"],
                    json.loads(path.read_text())["features"][0]["geometry"]))
    if transit.is_empty or not transit.is_valid or not transit.buffer(1e-7).covers(area):
        raise ValueError("Permitted transit polygon must be valid and contain the complete AOI")
    if not allow_exterior and transit.difference(area).area > 1e-6:
        raise ValueError("Exterior maneuvering requires the planar-only adapter; exterior terrain support is unverified")
    return transit


def load_inputs(config_path, *, allow_exterior=False):
    config = json.loads(config_path.read_text())
    mission_path = (config_path.parent / config["mission_path"]).resolve()
    mission = json.loads(mission_path.read_text())
    resolve = lambda path: (mission_path.parent / path).resolve()
    profile_path = resolve(mission["equipment_profile"]["path"])
    geometry_path = resolve(mission["study_geometry"]["path"])
    pinned = [(profile_path, mission["equipment_profile"]["sha256"]),
              (geometry_path, mission["study_geometry"]["sha256"])]
    for group, name in [("map", "analysis_dem"), ("map", "plot_context_dem"), ("target", "analysis_mask")]:
        pinned.append((resolve(mission[group][name+"_path"]), mission[group][name+"_sha256"]))
    for path, expected in pinned:
        if digest(path) != expected:
            raise ValueError(f"Pinned input changed: {path}")
    profile, geometry = json.loads(profile_path.read_text()), json.loads(geometry_path.read_text())
    initial = json.loads(resolve(mission["evaluation"]["initial_pose_resolution"]["result_path"]).read_text())
    if initial["mission_sha256"] != digest(mission_path) or not initial["stored_mission_pose_matches"]:
        raise ValueError("Resolve the current initial pose before constructing routes")
    if mission["route"]["entry_pose"] != mission["route"]["exit_pose"]:
        raise ValueError("Only a common closed gate is implemented")
    area_path = resolve(mission["target"]["aoi_geometry_path"])
    area = shape(transform_geom("EPSG:4326", mission["map"]["metric_planning_crs"],
                               json.loads(area_path.read_text())["features"][0]["geometry"]))
    transit_domain(mission, mission_path, area, allow_exterior=allow_exterior)
    sys.path.insert(0, config["source_repository"])
    from src.coverage_proxy_comparison import load_case_data
    case = load_case_data(Path(mission["map"]["analysis_dem_path"]).parent)
    provenance = {str(path): digest(path) for path, _ in pinned}
    for path in [config_path, mission_path, area_path, resolve(mission["route"]["allowed_transit_geometry_path"]),
                 case.run_dir / "planning_regions.tif", case.run_dir / "planning_regions.csv"]:
        provenance[str(path)] = digest(path)
    repo = Path(config["source_repository"])
    for name in ["fermat_connectors.py", "bounded_connectors.py", "route_curves.py",
                 "continuous_coverage_route.py", "coverage_proxy_comparison.py", "_vendor/pythonrobotics_dubins.py"]:
        path = repo / "src" / name
        provenance[str(path)] = digest(path)
    return config, mission, profile, geometry, area, case, provenance


def flat_swath(profile, mission):
    """Nominal flat-bottom derivation, not a terrain or acoustic performance test.

    For a downward fan at height h, across-track intersection x=h*tan(theta).
    Full footprint dimensions are h*beamwidth_along/cos(theta) and
    h*beamwidth_across/cos(theta)^2 (small-angle -3 dB approximation).
    Sorting these dimensions avoids assuming which one is the major axis.
    """
    sonar = profile["multibeam"]["nominal_acquisition_model"]
    quality = mission["task"]["quality"]
    h = mission["survey"]["nominal_offset_m"]
    theta = np.radians(np.linspace(*sonar["sector_bounds_deg"], sonar["beam_count"]))
    x = h * np.tan(theta)
    along = h * np.radians(sonar["along_track_beamwidth_deg"]) / np.cos(theta)
    across = h * np.radians(sonar["across_track_beamwidth_deg"]) / np.cos(theta)**2
    gaps = np.diff(x)
    spacing = np.maximum(np.r_[gaps[0], gaps], np.r_[gaps, gaps[-1]])
    ranges = h / np.cos(theta)
    gates = sonar["slant_range_bounds_m"]
    ok = ((np.maximum(along, across) <= quality["max_footprint_major_axis_m"])
          & (np.minimum(along, across) <= quality["max_footprint_minor_axis_m"])
          & (spacing <= quality["max_across_track_sample_spacing_m"])
          & (ranges >= gates[0]) & (ranges <= gates[1]))
    advance = mission["survey"]["nominal_speed_mps"] / sonar["ping_rate_hz"]
    if advance > quality["max_along_track_sample_spacing_m"] or not np.any(ok):
        raise ValueError("Nominal flat geometry does not meet the sampling/footprint screen")
    ids = np.flatnonzero(ok)
    if np.any(np.diff(ids) != 1):
        raise ValueError("Expected a contiguous usable nominal beam sector")
    return {"full_width_m": float(x[ids[-1]]-x[ids[0]]),
            "sector_bounds_deg": np.degrees(theta[ids[[0, -1]]]).tolist(),
            "nominal_ping_advance_m": advance, "beam_count_in_sector": len(ids),
            "definition": "flat_bottom_nominal_geometry_only_not_qualified_coverage"}


@dataclass
class Piece:
    kind: str
    region: int
    block: int
    curve: object


def unit(v):
    return v / np.linalg.norm(v)


def curve_tangent(part, end=False):
    if hasattr(part, "heading"):
        h = float(part.heading(float(end)))
        return np.array([np.cos(h), np.sin(h)])
    return unit(part.end-part.start)


class ConnectorFactory:
    """Reject outside curves rather than accepting a soft AOI penalty.

    Every curve is sampled much more finely than the DEM and checked inside a
    small guard. With chord spacing d and curvature <= 1/R the sagitta bound
    d^2/(8R) is well below that guard. This checks the reference trajectory,
    not a swept hull, tracking uncertainty or obstacle-free vertical envelope.
    """

    def __init__(self, area, radius, settings):
        self.area, self.radius, self.settings = area, radius, settings
        self.guard_area = area.buffer(-settings["containment_guard_m"])
        step = settings["check_step_m"]
        if step*step/(8*radius) >= settings["containment_guard_m"]:
            raise ValueError("Containment guard too small for the curve sampling bound")
        spacing = settings["detour_grid_spacing_m"]
        xmin, ymin, xmax, ymax = area.bounds
        self.vias = [np.array([x, y]) for x in np.arange(xmin, xmax, spacing)
                     for y in np.arange(ymin, ymax, spacing)
                     if area.boundary.distance(Point(x, y)) > 3*radius and area.contains(Point(x, y))]

    def inside(self, parts):
        return all(self.guard_area.covers(LineString(part.sample(self.settings["check_step_m"])))
                   for part in parts if part.length > 1e-8)

    def direct(self, p, q, t0, t1):
        from src.continuous_coverage_route import fermat_connector, _tangents_match
        from src.bounded_connectors import _word_parts, radius_ok
        from src._vendor.pythonrobotics_dubins import SOLVERS
        candidates = []
        parts, fallback = fermat_connector(p, q, t0, t1)
        if not fallback and radius_ok(parts, self.radius) and _tangents_match(parts, t0, t1) and self.inside(parts):
            candidates.append(parts)
        h0, h1 = np.arctan2(t0[1], t0[0]), np.arctan2(t1[1], t1[0])
        chord = q-p
        theta = np.arctan2(chord[1], chord[0])
        for factor in self.settings["scaffold_radius_factors"]:
            r = factor*self.radius
            for solver in SOLVERS:
                a, b, c, modes = solver((h0-theta) % math.tau, (h1-theta) % math.tau,
                                        np.linalg.norm(chord)/r)
                if a is None:
                    continue
                try:
                    parts, _ = _word_parts(p, q, h0, (a, b, c), modes, r, "fermat")
                except ValueError:
                    continue
                length = sum(part.length for part in parts)
                if candidates and length >= min(sum(part.length for part in v) for v in candidates):
                    continue
                if radius_ok(parts, self.radius) and _tangents_match(parts, t0, t1) and self.inside(parts):
                    candidates.append(parts)
        return min(candidates, key=lambda parts: sum(part.length for part in parts)) if candidates else None

    @lru_cache(maxsize=32768)
    def cached(self, pose0, pose1):
        p, q = np.array(pose0[:2]), np.array(pose1[:2])
        t0, t1 = np.array(pose0[2:]), np.array(pose1[2:])
        if np.linalg.norm(q-p) < 1e-7 and t0 @ t1 > 1-1e-10:
            return []
        direct = self.direct(p, q, t0, t1)
        if direct is not None:
            return direct
        # A bounded two-link detour can avoid the western AOI indentation.
        # A finite search failure is recorded, never called mathematical infeasibility.
        vias = sorted(self.vias, key=lambda v: np.linalg.norm(v-p)+np.linalg.norm(v-q))
        candidates = []
        for via in vias[:self.settings["maximum_via_trials"]]:
            heading = unit(unit(via-p)+unit(q-via)) if np.linalg.norm(unit(via-p)+unit(q-via)) > 1e-8 else unit(q-p)
            first = self.direct(p, via, t0, heading)
            if first is None:
                continue
            second = self.direct(via, q, heading, t1)
            if second is not None:
                candidates.append(first+second)
        if not candidates:
            raise ValueError("No inside, radius-checked Fermat connection found")
        return min(candidates, key=lambda parts: sum(part.length for part in parts))

    def connect(self, p, q, t0, t1):
        return self.cached(tuple([*p, *unit(t0)]), tuple([*q, *unit(t1)]))


def lines_in_polygon(polygon, heading, spacing, phase):
    from src.coverage_proxy_comparison import _line_components
    if polygon.is_empty:
        return []
    components = [polygon] if polygon.geom_type == "Polygon" else polygon.geoms
    xy = np.vstack([np.asarray(p.exterior.coords) for p in components if p.geom_type == "Polygon"])
    origin = xy.mean(axis=0)
    t = np.array([np.cos(np.radians(heading)), np.sin(np.radians(heading))])
    n = np.array([-t[1], t[0]])
    cross = (xy-origin) @ n
    width = np.ptp(cross)
    count = max(1, int(np.ceil(width/spacing)))
    offsets = (cross.max()+cross.min())/2 + (np.arange(count)-(count-1)/2+phase)*spacing
    raw = []
    for i, offset in enumerate(offsets):
        center = origin+offset*n
        intersections = _line_components(polygon.intersection(LineString([center-1000*t, center+1000*t])))
        intersections.sort(key=lambda line: np.mean(np.asarray(line.coords) @ t))
        for line in intersections:
            if line.length < 1e-5:
                continue
            pts = np.asarray([line.coords[0], line.coords[-1]])
            if (pts[1]-pts[0]) @ t < 0:
                pts = pts[::-1]
            if i % 2:
                pts = pts[::-1]
            raw.append(pts)
    return raw


def build_blocks(case, area, heading, spacing, phase, setback, adaptive, settings):
    from src.coverage_proxy_comparison import TrackSegment, absorb_operationally_small_components, mask_to_polygon
    from src.continuous_coverage_route import partition_sweep_blocks
    domain = area.buffer(-setback)
    absorptions, ownership = [], {}
    if adaptive:
        rows = {key: {**row, "d_m": spacing} for key, row in case.planning_rows.items()}
        cleaned, changes = absorb_operationally_small_components(
            replace(case, baseline_spacing_m=spacing, min_segment_length_m=settings["minimum_useful_length_in_spacings"]*spacing,
                    planning_rows=rows, primitives=()), settings["minimum_useful_strips_for_absorption"])
        absorptions = [asdict(item) for item in changes]
        ids = sorted(cleaned.planning_rows)
        areas = [(rid, mask_to_polygon(cleaned.planning_labels == rid, case.transform).intersection(area),
                  float(cleaned.planning_rows[rid]["psi_deg"])) for rid in ids]
    else:
        cleaned, areas = case, [(0, area, heading)]
    paths = []
    for rid, polygon, angle in areas:
        ownership[rid] = polygon
        for points in lines_in_polygon(polygon.intersection(domain), angle, spacing, phase):
            paths.append(TrackSegment(rid, rid, angle, spacing, tuple(map(tuple, points))))
    paths, _ = partition_sweep_blocks(paths)
    groups = {}
    for path in paths:
        groups.setdefault((path.region_id, path.pattern_id), []).append(np.asarray(path.points))
    blocks = [(rid, bid, points) for (rid, bid), points in groups.items()]
    return blocks, absorptions, ownership, cleaned.planning_labels


def block_ends(block, reverse):
    points = block[2]
    first, last = (points[-1][::-1], points[0][::-1]) if reverse else (points[0], points[-1])
    return first[0], last[-1], unit(first[1]-first[0]), unit(last[-1]-last[-2])


def order_blocks(blocks, gate):
    """Cheap deterministic ordering; actual connections are checked afterwards.

    This heuristic is explicitly not an optimal-distance or optimal-time solver.
    Both traversal directions are available and the gate is never discarded.
    """
    current, todo, order = gate.copy(), set(range(len(blocks))), []
    while todo:
        _, idx, rev = min((np.linalg.norm(block_ends(blocks[i], rev)[0]-current), i, rev)
                          for i in todo for rev in [False, True])
        order.append((idx, rev))
        current = block_ends(blocks[idx], rev)[1]
        todo.remove(idx)

    def cost(route):
        ends = [block_ends(blocks[idx], rev) for idx, rev in route]
        return (np.linalg.norm(ends[0][0]-gate) + np.linalg.norm(ends[-1][1]-gate)
                + sum(np.linalg.norm(a[1]-b[0]) for a, b in zip(ends[:-1], ends[1:])))

    for _ in range(10):
        old = cost(order)
        best, best_cost = order, old
        for i in range(len(order)):
            for j in range(i, len(order)):
                trial = order[:i] + [(idx, not rev) for idx, rev in order[i:j+1][::-1]] + order[j+1:]
                value = cost(trial)
                if value < best_cost-1e-8:
                    best, best_cost = trial, value
        order = best
        if best_cost >= old-1e-8:
            break
    return order


def make_route(blocks, gate, tangent, factory, order=None):
    from src.route_curves import CurvePart
    pieces = []
    order = order_blocks(blocks, gate) if order is None else order
    p, t = gate, tangent
    for idx, reverse in order:
        rid, bid, lines = blocks[idx]
        lines = [line[::-1] for line in lines[::-1]] if reverse else lines
        for number, line in enumerate(lines):
            tangent_next = unit(line[-1]-line[0])
            for part in factory.connect(p, line[0], t, tangent_next):
                pieces.append(Piece("transfer" if number == 0 else "turn", rid, bid, part))
            pieces.append(Piece("survey", rid, bid, CurvePart(line[0], line[-1])))
            p, t = line[-1], tangent_next
    for part in factory.connect(p, gate, t, tangent):
        pieces.append(Piece("return", 0, -1, part))
    return pieces, order


def nominal_union(pieces, area, swath, step):
    # A union is essential: repeated transit observations never count twice.
    paths = [LineString(piece.curve.sample(step)).buffer(swath/2, cap_style=2) for piece in pieces]
    all_area = unary_union(paths).intersection(area)
    survey_area = unary_union([p for p, piece in zip(paths, pieces) if piece.kind == "survey"]).intersection(area)
    return all_area, survey_area


def check_route(pieces, area, ownership, gate, tangent, radius, step, *, transit_area=None):
    if not pieces:
        raise ValueError("Empty candidate")
    joins = [np.linalg.norm(a.curve.end-b.curve.start) for a, b in zip(pieces[:-1], pieces[1:])]
    dots = [curve_tangent(a.curve, True) @ curve_tangent(b.curve) for a, b in zip(pieces[:-1], pieces[1:])]
    worst_curvature = max(piece.curve.max_abs_curvature for piece in pieces)
    outside = sum(LineString(piece.curve.sample(step)).difference(area).length for piece in pieces)
    permitted = area if transit_area is None else transit_area
    outside_permitted = sum(LineString(piece.curve.sample(step)).difference(permitted).length for piece in pieces)
    other_region = sum(LineString(piece.curve.sample(step)).difference(ownership[piece.region].buffer(1e-7)).length
                       for piece in pieces if piece.kind == "survey")
    error = max(np.linalg.norm(pieces[0].curve.start-gate), np.linalg.norm(pieces[-1].curve.end-gate))
    heading_error = max(np.degrees(np.arccos(np.clip(curve_tangent(pieces[0].curve) @ tangent, -1, 1))),
                        np.degrees(np.arccos(np.clip(curve_tangent(pieces[-1].curve, True) @ tangent, -1, 1))))
    result = {"max_join_gap_m": float(max(joins, default=0)), "gate_position_error_m": float(error),
              "gate_heading_error_deg": float(heading_error), "max_join_heading_error_deg": float(np.degrees(np.arccos(np.clip(min(dots, default=1), -1, 1)))),
              "outside_AOI_length_m": float(outside), "survey_length_outside_owner_m": float(other_region),
              "outside_permitted_transit_length_m": float(outside_permitted),
              "minimum_horizontal_radius_m": float(1/worst_curvature),
              "full_swept_hull_and_clearance": "unknown"}
    if (max(joins, default=0) > 1e-6 or error > 1e-6 or heading_error > 1e-3
            or min(dots, default=1) < 1-1e-6 or outside_permitted > 1e-6 or other_region > 1e-5
            or worst_curvature > (1+1e-8)/radius):
        raise ValueError(f"Candidate failed validation: {result}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1]/"missions/case1_t1_route_study.json")
    args = parser.parse_args()
    config_path = args.config.resolve()
    config, mission, profile, geometry, area, case, provenance = load_inputs(config_path)
    from src.coverage_proxy_comparison import minimum_rectangle_heading_deg
    out = (config_path.parent/config["output_directory"]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    swath = flat_swath(profile, mission)
    search = config["search"]
    gate_pose = mission["route"]["entry_pose"]
    gate = np.array([gate_pose["easting_m"], gate_pose["northing_m"]])
    tangent = np.array([np.sin(np.radians(gate_pose["heading_deg"])), np.cos(np.radians(gate_pose["heading_deg"]))])
    radius = profile["vehicle"]["nominal_planning_envelope"]["minimum_turn_radius_m"]
    effective_connections = dict(config["connections"])
    # The ray endpoint can be one standoff away horizontally. Add one raster
    # diagonal for four-corner interpolation support. This is a conservative
    # construction guard, not a reduced coverage target or a hull-clearance test.
    effective_connections["containment_guard_m"] += (mission["survey"]["nominal_offset_m"]
                                                      + np.hypot(case.transform.a, case.transform.e))
    factory = ConnectorFactory(area, radius, effective_connections)
    headings = search["global_headings_deg_from_east"][:]
    if search["include_AOI_rectangle_heading"]:
        headings.append(minimum_rectangle_heading_deg(area))
    trials, selected = [], {}
    for adaptive in [False, True]:
        name = "adaptive" if adaptive else "global"
        best = None
        for fraction in search["nominal_swath_spacing_fractions"]:
            spacing = swath["full_width_m"]*fraction
            for heading in ([None] if adaptive else headings):
                for phase in search["phase_fractions"]:
                    for setback in search["outer_endpoint_setbacks_m"]:
                        trial = {"design": name, "spacing_m": spacing, "heading_deg_from_east": heading,
                                 "phase_fraction": phase, "outer_endpoint_setback_m": setback}
                        try:
                            blocks, absorptions, ownership, labels = build_blocks(case, area, heading, spacing, phase, setback, adaptive, search)
                            pieces, order = make_route(blocks, gate, tangent, factory)
                            checks = check_route(pieces, area, ownership, gate, tangent, radius, config["connections"]["check_step_m"])
                            covered, survey = nominal_union(pieces, area, swath["full_width_m"], 0.25)
                            length = sum(piece.curve.length for piece in pieces)
                            coverage = covered.area/area.area
                            trial.update(status="planar_checks_pass", planar_length_m=length,
                                         nominal_flat_swath_union_fraction=coverage)
                            key = (0, length) if coverage >= .99 else (1, -coverage, length)
                            if best is None or key < best[0]:
                                best = key, pieces, trial.copy(), checks, absorptions, order, labels, covered, survey
                            print(f"{name}: heading={heading} spacing={spacing:.2f} phase={phase} setback={setback}: {length:.1f} m, nominal union {coverage:.3f}", flush=True)
                            # Prefer the smallest construction setback that can connect this pattern.
                            trials.append(trial)
                            break
                        except ValueError as exc:
                            trial.update(status="no_candidate_in_finite_construction", reason=str(exc))
                            trials.append(trial)
                    save_json(out/"candidate_search.json", trials)
        if best is None:
            raise RuntimeError(f"No complete {name} candidate found; see candidate_search.json")
        _, pieces, chosen, checks, absorptions, order, labels, covered, survey = best
        length_by_kind = {kind: float(sum(p.curve.length for p in pieces if p.kind == kind))
                          for kind in sorted({p.kind for p in pieces})}
        report = {"design": name, "selected_construction": chosen, "planar_checks": checks,
                  "length_by_kind_m": length_by_kind, "nominal_flat_swath_survey_only_fraction": survey.area/area.area,
                  "nominal_flat_swath_complete_fraction": covered.area/area.area,
                  "target_projected_area_m2": area.area, "region_absorptions": absorptions, "block_order": order,
                  "survey_strip_count": sum(p.kind == "survey" for p in pieces),
                  "block_count": len(order), "pieces": [{"kind": p.kind, "region": p.region, "block": p.block,
                                                         "curve": p.curve.parameters()} for p in pieces],
                  "qualified_coverage": "unknown_not_computed", "full_T1_acceptance": "unknown"}
        save_json(out/f"{name}_route.json", report)
        with rasterio.open(case.run_dir/"planning_regions.tif") as ds:
            metadata = ds.profile
        with rasterio.open(out/f"{name}_planning_regions.tif", "w", **metadata) as ds:
            ds.write(labels.astype(metadata["dtype"]), 1)
        selected[name] = {k: v for k, v in report.items() if k not in ["pieces", "region_absorptions"]}
    provenance[str(Path(__file__))] = digest(Path(__file__))
    save_json(out/"manifest.json", {"study_id": config["study_id"], "input_hashes": provenance,
                                   "nominal_flat_swath": swath, "config": config,
                                   "effective_connections": effective_connections,
                                   "selected": selected, "status": "closed_planar_geometry_only_3d_and_T1_checks_separate"})
    print(f"Saved two complete planar candidates to {out}", flush=True)


if __name__ == "__main__":
    main()
