"""Finite quality-repair construction; existing global strips remain unchanged.

Local isolated-strip scores propose repairs only. Their neutral endpoint tilt
and missing insertion context are not credited as final-route performance.
Every completed route must be screened again with its actual continuous pose.
"""

from __future__ import annotations

from contextlib import redirect_stdout
from copy import deepcopy
import io
import tempfile
from pathlib import Path

import numpy as np
from scipy import ndimage
from shapely.geometry import LineString, Point

from case1_route_geometry import (Piece, curve_tangent, unit, lines_in_polygon,
                                 make_route, check_route)
from case1_turn_aware import sequence_lines
from case1_multibeam_screen import reference_stations, screen


def persistent_failures(screens):
    """Unknown cells are reported separately, never treated as repair evidence."""
    target = screens[0]["target"]
    if any(not np.array_equal(item["target"], target) for item in screens):
        raise ValueError("Target masks differ across baseline screens")
    result = target.copy()
    for item in screens:
        score = item["best"][:, :, 0]
        result &= np.isfinite(score) & (score > 1)
    return result


def failure_patches(failed, transform, settings):
    dy, dx = abs(transform.e), transform.a
    reach = settings["cluster_link_radius_m"]
    rows, cols = np.mgrid[-int(np.ceil(reach/dy)):int(np.ceil(reach/dy))+1,
                         -int(np.ceil(reach/dx)):int(np.ceil(reach/dx))+1]
    disk = (rows*dy)**2+(cols*dx)**2 <= reach**2+1e-12
    expanded = ndimage.binary_dilation(failed, structure=disk)
    labels, count = ndimage.label(expanded, structure=np.ones((3, 3)))
    patches = []
    for label in range(1, count+1):
        r, c = np.where(failed & (labels == label))
        if not len(r):
            continue
        xy = np.column_stack((transform.c+(c+.5)*dx, transform.f+(r+.5)*transform.e))
        patches.append({"label": label, "count": len(r), "xy": xy})
    return sorted(patches, key=lambda p: (-p["count"], p["label"]))


def clipped_candidate(xy, heading, area, settings):
    """Make one local straight pass; never bridge a concavity in the AOI."""
    center = np.mean(xy, axis=0)
    direction = np.array([np.cos(np.radians(heading)), np.sin(np.radians(heading))])
    extent = (xy-center)@direction
    lo, hi = extent.min()-settings["candidate_endpoint_padding_m"], extent.max()+settings["candidate_endpoint_padding_m"]
    half = max((hi-lo)/2, settings["minimum_candidate_line_length_m"]/2)
    midpoint = center+(hi+lo)/2*direction
    cut = LineString([midpoint-half*direction, midpoint+half*direction]).intersection(area)
    parts = [cut] if cut.geom_type == "LineString" else getattr(cut, "geoms", [])
    parts = [p for p in parts if p.geom_type == "LineString" and p.length > 1]
    if not parts:
        return None
    selected = min(parts, key=lambda p: p.distance(Point(center)))
    line = np.array([selected.coords[0], selected.coords[-1]])
    if (line[1]-line[0])@direction < 0:
        line = line[::-1]
    return line


def propose_repairs(failed, case, area, terrain, rays, mission, profile, geometry,
                    screen_settings, settings):
    from src.route_curves import CurvePart
    patches = failure_patches(failed, case.transform, settings)
    candidates, audit = [], []
    local_mission = deepcopy(mission)
    local_mission["route"]["entry_payload_tilt_deg"] = settings["local_screen_endpoint_tilt_deg"]
    local_settings = dict(screen_settings, station_step_m=settings["local_screen_station_step_m"])
    # Both traversal directions matter: the payload has asymmetric tilt limits.
    # The local endpoint constraint is only a proposal model; full-route quality
    # will be recomputed, rather than unioned with these optimistic estimates.
    with tempfile.TemporaryDirectory(prefix="lass_target_candidates_") as tmp:
        for rank, patch in enumerate(patches):
            entry = {"patch_id": patch["label"], "persistent_failed_cells": patch["count"],
                     "centroid_east_north_m": np.mean(patch["xy"], axis=0).tolist(),
                     "status": "not_searched_candidate_patch_limit"}
            audit.append(entry)
            if rank >= settings["maximum_candidate_patches"]:
                continue
            entry["status"] = "searched"
            for heading in settings["candidate_headings_deg_from_east"]:
                line = clipped_candidate(patch["xy"], heading, area, settings)
                if line is None:
                    continue
                for reverse in (False, True):
                    oriented = line[::-1].copy() if reverse else line.copy()
                    piece = Piece("survey", 0, patch["label"], CurvePart(*oriented))
                    try:
                        stations = reference_stations([piece], terrain, rays, local_mission,
                                                      profile, geometry, local_settings)
                        with redirect_stdout(io.StringIO()):
                            best, _ = screen("candidate", stations, rays, case, failed, local_mission,
                                             profile, local_settings, Path(tmp))
                    except ValueError as error:
                        entry.setdefault("rejected_local_models", []).append(str(error))
                        continue
                    gain = failed & (best[:, :, 0] <= 1)
                    if gain.sum() >= settings["minimum_predicted_new_target_cells"]:
                        candidates.append({"patch": patch["label"], "heading": heading,
                                           "reverse": reverse, "line": oriented, "gain": gain})
            print(f"Repair proposal {rank+1}/{min(len(patches), settings['maximum_candidate_patches'])}: "
                  f"{patch['count']} persistent failures; {len(candidates)} viable candidates so far", flush=True)
    shortlisted = []
    for patch in patches:
        options = [c for c in candidates if c["patch"] == patch["label"]]
        options.sort(key=lambda c: -np.sum(c["gain"])/np.linalg.norm(c["line"][1]-c["line"][0]))
        shortlisted.extend(options[:settings["maximum_connection_candidates_per_patch"]])
    return shortlisted, audit


def route_gaps(pieces, gate, tangent):
    """Expose each original connection without changing any oriented strip."""
    survey = [i for i, p in enumerate(pieces) if p.kind == "survey"]
    gaps = []
    for left, right in zip([-1]+survey, survey+[len(pieces)]):
        p = gate if left == -1 else pieces[left].curve.end
        q = gate if right == len(pieces) else pieces[right].curve.start
        t0 = tangent if left == -1 else curve_tangent(pieces[left].curve, True)
        t1 = tangent if right == len(pieces) else curve_tangent(pieces[right].curve)
        old_length = sum(v.curve.length for v in pieces[left+1:right])
        gaps.append({"left": left, "right": right, "p": p, "q": q, "t0": t0, "t1": t1,
                     "old_length": old_length})
    return gaps


def insert_repairs(pieces, candidates, gate, tangent, factory, settings):
    from src.route_curves import CurvePart
    gaps = route_gaps(pieces, gate, tangent)
    options, option_audit = [], []
    for index, candidate in enumerate(candidates):
        line, direct = candidate["line"], unit(candidate["line"][1]-candidate["line"][0])
        nearby = sorted(range(len(gaps)), key=lambda i: (
            np.linalg.norm(gaps[i]["p"]-line[0])+np.linalg.norm(gaps[i]["q"]-line[1]), i))
        for gap_id in nearby[:settings["insertion_gap_candidates"]]:
            gap = gaps[gap_id]
            try:
                before = factory.connect(gap["p"], line[0], gap["t0"], direct)
                after = factory.connect(line[1], gap["q"], direct, gap["t1"])
            except ValueError:
                continue
            replacement = ([Piece("transfer", 0, candidate["patch"], p) for p in before]
                           +[Piece("survey", 0, candidate["patch"], CurvePart(*line))]
                           +[Piece("transfer", 0, candidate["patch"], p) for p in after])
            delta = sum(v.curve.length for v in replacement)-gap["old_length"]
            options.append({"candidate": index, "gap": gap_id, "delta": delta, "pieces": replacement})
        if index % 20 == 0:
            print(f"Costing repair connections {index+1}/{len(candidates)}", flush=True)
    length = sum(v.curve.length for v in pieces)
    budget = length*settings["maximum_extra_complete_planar_length_fraction"]
    used_gaps, used_patches, selected = set(), set(), []
    credited = np.zeros_like(candidates[0]["gain"]) if candidates else None
    spent = 0.
    while options:
        feasible = []
        for option in options:
            candidate = candidates[option["candidate"]]
            gain = int(np.sum(candidate["gain"] & ~credited))
            if (option["gap"] in used_gaps or candidate["patch"] in used_patches
                or spent+option["delta"] > budget+1e-8
                or gain < settings["minimum_predicted_new_target_cells"]):
                continue
            feasible.append((gain/max(option["delta"], 1.), gain, -option["delta"], option))
        if not feasible:
            break
        _, gain, _, chosen = max(feasible, key=lambda v: v[:3])
        candidate = candidates[chosen["candidate"]]
        selected.append(chosen)
        spent += chosen["delta"]
        credited |= candidate["gain"]
        used_gaps.add(chosen["gap"])
        used_patches.add(candidate["patch"])
        option_audit.append({"patch_id": candidate["patch"], "heading_axis_deg": candidate["heading"],
            "reverse": candidate["reverse"], "line_east_north_m": candidate["line"].tolist(),
            "original_connection_index": chosen["gap"], "added_complete_length_m": chosen["delta"],
            "predicted_marginal_target_cells": gain, "cumulative_extra_length_m": spent})
    by_gap = {v["gap"]: v for v in selected}
    result = []
    for i, gap in enumerate(gaps):
        result.extend(by_gap[i]["pieces"] if i in by_gap else pieces[gap["left"]+1:gap["right"]])
        if gap["right"] < len(pieces):
            result.append(pieces[gap["right"]])
    if abs(sum(v.curve.length for v in result)-length-spent) > 1e-6:
        raise AssertionError("Insertion cost excluded a route component")
    old = [(tuple(v.curve.start), tuple(v.curve.end)) for v in pieces if v.kind == "survey"]
    kept = [v for v in result if any(v is original for original in pieces if original.kind == "survey")]
    if old != [(tuple(v.curve.start), tuple(v.curve.end)) for v in kept]:
        raise AssertionError("Original oriented global strip inventory changed")
    return result, option_audit


def matched_dense(area, heading, original_spacing, target_length, gate, tangent,
                  factory, ordering, settings):
    """Match actual closed-route cost, not spacing inversely proportional to length.

    Strip counts and the best finite connection order change discontinuously.
    Search a bounded grid and refine near promising spacings; no monotonic root
    assumption and no extra loops solely to pad the distance budget.
    """
    tested, audit, best = set(), [], None
    fractions = np.linspace(*settings["spacing_fraction_bounds"], settings["coarse_spacing_trials"])
    step = float(fractions[1]-fractions[0])
    def trial(fraction, phase):
        nonlocal best
        key = (round(float(fraction), 8), phase)
        if key in tested or not settings["spacing_fraction_bounds"][0] <= fraction <= settings["spacing_fraction_bounds"][1]:
            return
        tested.add(key)
        spacing = original_spacing*float(fraction)
        lines = lines_in_polygon(area, heading, spacing, phase)
        try:
            ordered = sequence_lines(lines, factory, ordering, gate, tangent)
            pieces, _ = make_route([(0, 0, ordered)], gate, tangent, factory, [(0, False)])
        except ValueError as error:
            audit.append({"spacing_m": spacing, "phase": phase, "status": "no_feasible_finite_order", "reason": str(error)})
            return
        length = sum(v.curve.length for v in pieces)
        error = abs(length-target_length)/target_length
        row = {"spacing_m": spacing, "fraction": float(fraction), "phase": phase,
               "planar_length_m": length, "relative_length_mismatch": error, "strips": len(lines)}
        audit.append(row)
        print(f"Dense global: spacing {spacing:.3f} m, phase {phase:g}: {length:.1f} m, mismatch {error:.2%}", flush=True)
        if best is None or error < best[0]:
            best = error, pieces, row
    for fraction in fractions:
        for phase in settings["phase_fractions"]:
            trial(fraction, phase)
    if best is None:
        raise ValueError("No feasible denser global candidate")
    for _ in range(settings["refinement_rounds"]):
        if best[0] < settings["relative_length_tolerance"]:
            break
        center = best[2]["fraction"]
        for fraction in np.linspace(center-step/2, center+step/2, settings["refinement_trials"]):
            for phase in settings["phase_fractions"]:
                trial(fraction, phase)
        step /= 2
    return best[1], best[2], audit


def route_record(name, pieces, area, transit, gate, tangent, radius, check_step, construction):
    checks = check_route(pieces, area, {p.region: area for p in pieces}, gate, tangent,
                         radius, check_step, transit_area=transit)
    return {"design": name, "selected_construction": {**construction,
                "planar_length_m": sum(p.curve.length for p in pieces)},
            "planar_checks": checks,
            "length_by_kind_m": {kind: sum(p.curve.length for p in pieces if p.kind == kind)
                                 for kind in sorted({p.kind for p in pieces})},
            "survey_strip_count": sum(p.kind == "survey" for p in pieces),
            "pieces": [{"kind": p.kind, "region": p.region, "block": p.block,
                        "curve": p.curve.parameters()} for p in pieces],
            "complete_3d_length_m": None, "complete_duration_h": None,
            "full_T1_acceptance": "unknown", "exterior_standoff_and_clearance": "unknown_unsupported_terrain"}
