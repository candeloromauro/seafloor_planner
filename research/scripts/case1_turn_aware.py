"""Turn-cost refinement of the frozen Case 1 survey-line sets.

Operational groups may dissolve boundaries; the original terrain classification
and every survey segment remain unchanged. All cost comparisons include actual
inside-AOI, radius-checked Fermat connections, including the common gate.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import json

import numpy as np
import rasterio

from case1_route_geometry import (ConnectorFactory, block_ends, build_blocks, check_route,
                                 digest, flat_swath, load_inputs, make_route, nominal_union,
                                 order_blocks, save_json, unit)


def connection_cost(factory, p, q, t0, t1):
    try:
        return sum(part.length for part in factory.connect(p, q, t0, t1))
    except ValueError:
        return np.inf


def tour_cost(order, costs, internal, start, finish):
    return float(start[order[0]] + finish[order[-1]] + sum(internal[v] for v in order)
                 + sum(costs[a, b] for a, b in zip(order[:-1], order[1:])))


def optimize_closed(costs, internal, start, finish, seeds=(), passes=25):
    """Finite directed local search with a fixed gate, never an open tour.

    Both directions of every block are available. Reversals and relocations are
    evaluated using the complete cost, so asymmetric connections and the final
    return cannot disappear from an improvement calculation.
    """
    count = len(internal)//2
    candidates = [list(v) for v in seeds]
    for first in range(2*count):
        if not np.isfinite(start[first]):
            continue
        route, remaining = [first], set(range(count)) - {first//2}
        while remaining:
            options = [2*i+r for i in sorted(remaining) for r in (0, 1)]
            chosen = min(options, key=lambda j: (costs[route[-1], j], j))
            if not np.isfinite(costs[route[-1], chosen]):
                break
            route.append(chosen)
            remaining.remove(chosen//2)
        if not remaining:
            candidates.append(route)
    if not candidates:
        raise ValueError("No complete route in the finite connection graph")
    value = lambda route: tour_cost(route, costs, internal, start, finish)
    best = min(candidates, key=value)
    score = value(best)
    if not np.isfinite(score):
        raise ValueError("No feasible gate-to-gate ordering in finite connection graph")
    initial = score
    moves = 0
    for _ in range(passes):
        improved, candidate_score = best, score
        for i in range(count):
            for j in range(i, count):
                trial = best[:i] + [v ^ 1 for v in best[i:j+1][::-1]] + best[j+1:]
                cost = value(trial)
                if cost < candidate_score-1e-7:
                    improved, candidate_score = trial, cost
            shortened = best[:i]+best[i+1:]
            for j in range(count):
                for v in (best[i], best[i] ^ 1):
                    trial = shortened[:j]+[v]+shortened[j:]
                    cost = value(trial)
                    if cost < candidate_score-1e-7:
                        improved, candidate_score = trial, cost
        if candidate_score >= score-1e-7:
            break
        best, score, moves = improved, candidate_score, moves+1
    return best, {"greedy_cost_m": initial, "refined_cost_m": score, "accepted_moves": moves}


def order_with_turns(blocks, factory, settings, gate=None, tangent=None):
    """Build a sparse actual-turn-cost graph; Euclidean distance only prunes it.

    Nearest-neighbor candidates plus original consecutive links keep the search
    bounded. Excluded links are not called physically infeasible. Internal
    connections are checked in both directions, not assumed symmetric.
    """
    states = [block_ends(block, reverse) for block in blocks for reverse in (False, True)]
    n = len(states)
    costs, internal = np.full((n, n), np.inf), np.zeros(n)
    for i, (_, _, lines) in enumerate(blocks):
        for rev in (0, 1):
            oriented = [v[::-1] for v in lines[::-1]] if rev else lines
            internal[2*i+rev] = sum(np.linalg.norm(v[-1]-v[0]) for v in oriented)
            for a, b in zip(oriented[:-1], oriented[1:]):
                internal[2*i+rev] += connection_cost(factory, a[-1], b[0], unit(a[-1]-a[0]), unit(b[-1]-b[0]))
    for a, (_, p, _, t0) in enumerate(states):
        neighbors = sorted((j for j in range(len(blocks)) if j != a//2),
                           key=lambda j: min(np.linalg.norm(states[2*j+r][0]-p) for r in (0, 1)))
        included = set(neighbors[:settings["neighbor_blocks"]])
        included.update(j for j in (a//2-1, a//2+1) if 0 <= j < len(blocks))
        for j in sorted(included):
            for r in (0, 1):
                b = 2*j+r
                q, _, t1, _ = states[b]
                costs[a, b] = connection_cost(factory, p, q, t0, t1)
    start, finish = np.zeros(n), np.zeros(n)
    seeds = [list(range(0, n, 2))]
    if gate is not None:
        for i, (p, q, t0, t1) in enumerate(states):
            start[i] = connection_cost(factory, gate, p, tangent, t0)
            finish[i] = connection_cost(factory, q, gate, t1, tangent)
        old = order_blocks(blocks, gate)
        seed = [2*i+int(r) for i, r in old]
        # Preserve the old feasible ordering even if an edge lies outside the
        # nearest-neighbor graph, so refinement cannot lose it by pruning.
        for a, b in zip(seed[:-1], seed[1:]):
            costs[a, b] = connection_cost(factory, states[a][1], states[b][0], states[a][3], states[b][2])
        seeds.append(seed)
    order, report = optimize_closed(costs, internal, start, finish, seeds, settings["local_search_passes"])
    return [(v//2, bool(v % 2)) for v in order], report


def sequence_lines(lines, factory, settings, gate=None, tangent=None):
    blocks = [(0, i, [line]) for i, line in enumerate(lines)]
    order, _ = order_with_turns(blocks, factory, settings, gate, tangent)
    return [lines[i][::-1] if reverse else lines[i] for i, reverse in order]


def axial_difference(a, b):
    return abs((a-b+90) % 180-90)


def compatible(members, rows, settings):
    # Complete-link compatibility prevents gradual merging from spanning an
    # arbitrarily wide range of headings or terrain slopes through a chain.
    return (len({int(rows[i]["cls"]) for i in members}) == 1
            and all(axial_difference(float(rows[a]["psi_deg"]), float(rows[b]["psi_deg"]))
                    <= settings["maximum_heading_difference_deg"]
                    and abs(float(rows[a]["mean_slope_deg"])-float(rows[b]["mean_slope_deg"]))
                    <= settings["maximum_mean_slope_difference_deg"]
                    for a in members for b in members))


def refine(blocks, ownership, rows, labels, factory, gate, tangent, settings, adaptive):
    groups = {}
    for rid, _, lines in blocks:
        groups.setdefault(rid, []).extend(lines)
    sequenced = []
    for rid, lines in groups.items():
        print(f"  sequencing region {rid}: {len(lines)} strips", flush=True)
        lines = sequence_lines(lines, factory, settings, None if adaptive else gate, tangent)
        sequenced.append((rid, rid, lines))
    order, report = order_with_turns(sequenced, factory, settings, gate, tangent)
    pieces, _ = make_route(sequenced, gate, tangent, factory, order)
    score = sum(p.curve.length for p in pieces)
    audit = [{"operation": "turn_aware_strip_and_group_order", **report, "complete_planar_length_m": score}]
    audit.append({"operation": "same_region_fragment_consolidation", "previous_sweep_blocks": len(blocks),
                  "operational_groups": len(sequenced), "survey_lines_changed": False})
    members = {rid: [rid] for rid in groups}
    for _ in range(settings["maximum_merges"] if adaptive else 0):
        ids = sorted(members)
        proposals = []
        for index, a in enumerate(ids):
            for b in ids[index+1:]:
                boundary = ownership[a].boundary.intersection(ownership[b].boundary).length
                if boundary >= settings["minimum_shared_boundary_m"] and compatible(members[a]+members[b], rows, settings):
                    proposals.append((-boundary, a, b))
        best = None
        proposals_evaluated = []
        for _, a, b in sorted(proposals):
            combined = sequence_lines(next(v[2] for v in sequenced if v[0] == a)
                                      + next(v[2] for v in sequenced if v[0] == b), factory, settings)
            trial = [v for v in sequenced if v[0] not in (a, b)]+[(a, a, combined)]
            trial_order, _ = order_with_turns(trial, factory, settings, gate, tangent)
            trial_pieces, _ = make_route(trial, gate, tangent, factory, trial_order)
            cost = sum(p.curve.length for p in trial_pieces)
            proposals_evaluated.append({"regions": [a, b], "complete_length_m": cost, "saving_m": score-cost})
            if cost < score-settings["minimum_complete_route_saving_m"] and (best is None or cost < best[0]):
                best = cost, a, b, trial, trial_order, trial_pieces
        if best is None:
            audit.append({"operation": "adjacent_merge_search_complete", "compatible_proposals": proposals_evaluated,
                          "outcome": "no_compatible_merge_with_required_complete_route_saving"})
            break
        cost, a, b, sequenced, order, pieces = best
        audit.append({"operation": "compatible_adjacent_operational_group_merge", "kept": a, "absorbed": b,
                      "source_regions": members[a]+members[b], "before_length_m": score,
                      "after_length_m": cost, "saving_m": score-cost,
                      "survey_lines_changed": False})
        print(f"  merged {b} into {a}: saved {score-cost:.1f} m over complete route", flush=True)
        members[a] += members.pop(b)
        ownership[a] = ownership[a].union(ownership.pop(b))
        labels[labels == b] = a
        score = cost
    return pieces, order, sequenced, ownership, labels, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1]/"missions/case1_t1_route_study.json")
    args = parser.parse_args()
    config_path = args.config.resolve()
    config, mission, profile, geometry, area, case, provenance = load_inputs(config_path)
    settings = config["turn_aware_refinement"]
    baseline = (config_path.parent/settings["baseline_directory"]).resolve()
    out = (config_path.parent/config["output_directory"]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    gate_pose = mission["route"]["entry_pose"]
    gate = np.array([gate_pose["easting_m"], gate_pose["northing_m"]])
    tangent = np.array([np.sin(np.radians(gate_pose["heading_deg"])), np.cos(np.radians(gate_pose["heading_deg"]))])
    radius = profile["vehicle"]["nominal_planning_envelope"]["minimum_turn_radius_m"]
    effective = dict(config["connections"])
    effective["containment_guard_m"] += mission["survey"]["nominal_offset_m"]+np.hypot(case.transform.a, case.transform.e)
    factory = ConnectorFactory(area, radius, effective)
    swath = flat_swath(profile, mission)
    selected = {}
    for name in ("global", "adaptive"):
        old = json.loads((baseline/f"{name}_route.json").read_text())
        chosen = dict(old["selected_construction"])
        blocks, absorptions, ownership, labels = build_blocks(case, area, chosen["heading_deg_from_east"],
                chosen["spacing_m"], chosen["phase_fraction"], chosen["outer_endpoint_setback_m"], name == "adaptive", config["search"])
        print(f"{name}: refining frozen set of {sum(len(v[2]) for v in blocks)} strips", flush=True)
        rows = {rid: {**row, "mean_slope_deg": float(np.degrees(np.nanmean(case.slope[labels == rid])))}
                for rid, row in case.planning_rows.items() if np.any(labels == rid)}
        pieces, order, groups, ownership, labels, audit = refine(blocks, ownership, rows,
                labels.copy(), factory, gate, tangent, settings, name == "adaptive")
        checks = check_route(pieces, area, ownership, gate, tangent, radius, config["connections"]["check_step_m"])
        length = sum(p.curve.length for p in pieces)
        covered, survey = nominal_union(pieces, area, swath["full_width_m"], .25)
        # Guard against accidental line deletion or orientation/spacing changes.
        source_lines = sorted(tuple(np.round(sorted(p[0:2].tolist()), 6).ravel()) for _, _, lines in blocks for p in lines)
        new_lines = sorted(tuple(np.round(sorted([p.curve.start.tolist(), p.curve.end.tolist()]), 6).ravel())
                           for p in pieces if p.kind == "survey")
        if source_lines != new_lines:
            raise ValueError("Refinement changed the survey-line inventory")
        old_lines = sorted(tuple(np.round(sorted([p["curve"]["start"], p["curve"]["end"]]), 6).ravel())
                           for p in old["pieces"] if p["kind"] == "survey")
        if old_lines != new_lines:
            raise ValueError("Current survey inputs no longer match the archived comparison")
        if length > old["selected_construction"]["planar_length_m"]+1e-6:
            raise ValueError("Refinement increased complete planar length")
        chosen.update(planar_length_m=length, nominal_flat_swath_union_fraction=covered.area/area.area,
                      refinement="actual_turn_costs_frozen_survey_lines")
        report = {"design": name, "selected_construction": chosen, "planar_checks": checks,
                  "length_by_kind_m": {k: sum(p.curve.length for p in pieces if p.kind == k) for k in sorted({p.kind for p in pieces})},
                  "nominal_flat_swath_survey_only_fraction": survey.area/area.area,
                  "nominal_flat_swath_complete_fraction": covered.area/area.area, "target_projected_area_m2": area.area,
                  "region_absorptions": absorptions, "turn_aware_audit": audit, "block_order": order,
                  "survey_strip_count": len(new_lines), "block_count": len(groups),
                  "pieces": [{"kind": p.kind, "region": p.region, "block": p.block, "curve": p.curve.parameters()} for p in pieces],
                  "qualified_coverage": "unknown_not_computed", "full_T1_acceptance": "unknown"}
        save_json(out/f"{name}_route.json", report)
        with rasterio.open(case.run_dir/"planning_regions.tif") as ds:
            metadata = ds.profile
        with rasterio.open(out/f"{name}_planning_regions.tif", "w", **metadata) as ds:
            ds.write(labels.astype(metadata["dtype"]), 1)
        selected[name] = {k: v for k, v in report.items() if k not in ("pieces", "region_absorptions")}
        provenance[str(baseline/f"{name}_route.json")] = digest(baseline/f"{name}_route.json")
        print(f"{name}: {length:.1f} m, {len(groups)} groups, survey inventory preserved", flush=True)
    for path in (Path(__file__), Path(__file__).with_name("case1_route_geometry.py")):
        provenance[str(path)] = digest(path)
    save_json(out/"manifest.json", {"study_id": config["study_id"], "input_hashes": provenance,
              "nominal_flat_swath": swath, "config": config, "effective_connections": effective,
              "selected": selected, "status": "turn_aware_closed_geometry_3d_checks_separate"})


if __name__ == "__main__":
    main()
