"""Presentation figures and a bounded interpretation of the repair experiment."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LightSource, Normalize, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np

from case1_boundary_routes import fill_polygon
from case1_route_geometry import digest, save_json
from case1_route_report import read_pieces


NAMES = ("global", "hybrid", "dense", "adaptive")
TITLES = {"global": "Global lawn mower", "hybrid": "Global + targeted passes",
          "dense": "Denser global: matched distance", "adaptive": "Current terrain-adaptive route"}


def report(c):
    out, area, transit, case, mission = (c[key] for key in ("out", "area", "transit", "case", "mission"))
    available = sorted(out.glob("station_*m/comparison.json"),
                       key=lambda p: json.loads(p.read_text())["settings"]["station_step_m"])
    if not available:
        raise ValueError("No completed evaluation to report")
    data = json.loads(available[0].read_text())
    step = data["settings"]["station_step_m"]
    rows = {row["design"]: row for row in data["rows"]}
    bins = {name: dict(np.load(rows[name]["cell_screen_path"])) for name in NAMES}
    routes = {name: json.loads(((c["route_dir"] if name in ("global", "adaptive") else out)
                               /f"{name}_route.json").read_text()) for name in NAMES}
    target = bins["global"]["target"]
    passed = {name: target & (bins[name]["best"][:, :, 0] <= 1) for name in NAMES}
    common = target.copy()
    for name in NAMES:
        common &= np.isfinite(bins[name]["best"][:, :, 0])
    repairs = json.loads((out/"repair_search.json").read_text())
    failed = np.load(out/"repair_targets.npz")["persistent_failed"]
    baseline_length = rows["global"]["complete_planar_length_m"]
    baseline_pct = rows["global"]["joint_local_screen_pass_cell_pct"]
    for name in NAMES:
        rows[name].update(
            length_increase_vs_global_pct=100*(rows[name]["complete_planar_length_m"]/baseline_length-1),
            pass_change_vs_global_percentage_points=rows[name]["joint_local_screen_pass_cell_pct"]-baseline_pct,
            newly_passing_cells_vs_global=int(np.sum(passed[name] & ~passed["global"])),
            newly_failing_or_unscored_cells_vs_global=int(np.sum(passed["global"] & ~passed[name])),
            persistent_target_cells_repaired=int(np.sum(passed[name] & failed)),
            pass_pct_on_common_scored_cells=float(100*np.mean(passed[name][common])),
            passing_cell_fraction_per_planar_km=float(np.sum(passed[name])/target.sum()
                                                     /(rows[name]["complete_planar_length_m"]/1000)))
    sensitivity = []
    for path in available:
        item = json.loads(path.read_text())
        sensitivity.append({"station_step_m": item["settings"]["station_step_m"],
            **{row["design"]: row["joint_local_screen_pass_cell_pct"] for row in item["rows"]}})
    match = 100*(rows["dense"]["complete_planar_length_m"]/rows["hybrid"]["complete_planar_length_m"]-1)
    save_json(out/"comparison_summary.json", {"rows": [rows[name] for name in NAMES],
        "evaluation_station_step_m": step, "dense_vs_hybrid_length_difference_pct": match,
        "common_scored_cell_count": int(common.sum()), "numerical_sensitivity": sensitivity,
        "scope": c["settings"]["scope"], "full_T1_acceptance": "unknown"})
    origin = np.array(mission["evaluation"]["pilot_gate_map"]["plot_origin_east_north_m"])
    extent = [case.transform.c-origin[0], case.transform.c+case.dem.shape[1]*case.transform.a-origin[0],
              case.transform.f+case.dem.shape[0]*case.transform.e-origin[1], case.transform.f-origin[1]]
    bounds = np.array(transit.bounds)-np.tile(origin, 2)
    rgb = LightSource(315, 45).shade(case.dem, cmap=plt.get_cmap("viridis"),
        norm=Normalize(np.nanmin(case.dem[target]), np.nanmax(case.dem[target])),
        vert_exag=1, dx=case.transform.a, dy=abs(case.transform.e), blend_mode="soft")
    rgb[~target, :3], rgb[~target, 3] = 1, 0
    gate = c["gate"]-origin

    def base(ax, bathymetry=True):
        fill_polygon(ax, transit.difference(area), origin, facecolor="#f2f2f2", edgecolor="#c6c6c6",
                     linewidth=0, hatch="///", zorder=0)
        if bathymetry:
            ax.imshow(rgb, extent=extent, origin="upper", zorder=1)
        for poly, color, style in [(area, "black", "-"), (transit, "#777777", "--")]:
            xy = np.asarray(poly.exterior.coords)-origin
            ax.plot(*xy.T, color=color, lw=.6, ls=style, zorder=4)
        ax.set(xlim=(bounds[0]-2, bounds[2]+2), ylim=(bounds[1]-2, bounds[3]+2),
               xlabel="East [m]", ylabel="North [m]", aspect="equal")
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(5))

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.4), layout="constrained", sharex=True, sharey=True)
    for ax, name in zip(axes.ravel(), NAMES):
        base(ax)
        for piece in read_pieces(routes[name]):
            xy = piece.curve.sample(.2)-origin
            ax.plot(*xy.T, color="#172c4b", lw=.55, zorder=2)
        ax.scatter(*gate, marker="*", s=90, color="white", edgecolor="black", zorder=5)
        if name == "hybrid":
            for insert in repairs["insertions"]:
                xy = np.array(insert["line_east_north_m"])-origin
                ax.plot(*xy.T, color="#d02054", lw=1.5, zorder=3)
        ax.set_title(f"{TITLES[name]}\n{rows[name]['complete_planar_length_m']/1000:.3f} km | "
                     f"{rows[name]['survey_strip_count']} survey strips", fontsize=12)
    fig.suptitle("Case 1 | Complete routes, including turns and transfers", fontsize=16)
    fig.legend(handles=[Line2D([], [], color="#172c4b", lw=1, label="Complete route"),
        Line2D([], [], color="#d02054", lw=1.5, label="Additional targeted survey passes"),
        Patch(facecolor="#f2f2f2", edgecolor="#c6c6c6", hatch="///", label="Exterior heights unverified")],
        loc="outside lower center", ncol=3, fontsize=9)
    fig.savefig(out/"case1_targeted_routes.png", dpi=220)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.4), layout="constrained", sharex=True, sharey=True)
    for ax, name in zip(axes.ravel(), NAMES):
        base(ax, False)
        score = bins[name]["best"][:, :, 0]
        state = np.where(np.isfinite(score), np.where(score <= 1, 2, 1), 0)
        ax.imshow(np.ma.masked_where(~target, state), extent=extent, origin="upper",
                  cmap=ListedColormap(["#bbbbbb", "#d75543", "#71b69a"]), vmin=-.5, vmax=2.5,
                  interpolation="nearest", zorder=1)
        ax.set_title(f"{TITLES[name]}\n{rows[name]['joint_local_screen_pass_cell_pct']:.2f}% passing hit bins", fontsize=12)
    fig.suptitle("Multibeam geometry | At least one jointly passing observation per 0.5 m DEM bin\n"
                 "Not full-cell coverage or 5 cm mapping-product qualification", fontsize=14)
    fig.legend(handles=[Patch(facecolor=color, label=label) for color, label in
        [("#71b69a", "Passing hit"), ("#d75543", "Scored, no passing hit"), ("#bbbbbb", "Unscored / unsupported")]],
        loc="outside lower center", ncol=3, fontsize=10)
    fig.savefig(out/"case1_targeted_multibeam_screen.png", dpi=220)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 6.2), sharex=True, sharey=True)
    for ax, name in zip(axes, ("hybrid", "dense")):
        base(ax, False)
        state = np.zeros(target.shape)
        state[~passed["global"] & passed[name]] = 1
        state[passed["global"] & ~passed[name]] = 2
        state[~passed["global"] & ~passed[name]] = 3
        ax.imshow(np.ma.masked_where(~target, state), extent=extent, origin="upper",
            cmap=ListedColormap(["#ececec", "#078564", "#e99e2b", "#ba3343"]),
            vmin=-.5, vmax=3.5, interpolation="nearest", zorder=1)
        ax.set_title(f"{TITLES[name]}\n{rows[name]['newly_passing_cells_vs_global']} gained / "
                     f"{rows[name]['newly_failing_or_unscored_cells_vs_global']} lost hit bins", fontsize=12)
    fig.suptitle("Changes relative to the original global route", fontsize=14, y=.97)
    fig.legend(handles=[Patch(facecolor=color, label=label) for color, label in
        [("#ececec", "Both pass"), ("#078564", "Newly passing"), ("#e99e2b", "Newly failing / unscored"),
         ("#ba3343", "Neither passes")]], loc="lower center", bbox_to_anchor=(.5, .01), ncol=4, fontsize=9)
    fig.subplots_adjust(left=.065, right=.99, bottom=.16, top=.82, wspace=.13)
    fig.savefig(out/"case1_targeted_changes.png", dpi=220)
    plt.close(fig)

    table_rows = []
    for name in NAMES:
        row = rows[name]
        table_rows.append([TITLES[name], f"{row['complete_planar_length_m']/1000:.3f}",
            f"{row['length_increase_vs_global_pct']:+.1f}%", f"{row['joint_local_screen_pass_cell_pct']:.2f}%",
            f"{row['pass_change_vs_global_percentage_points']:+.2f}", f"{row['persistent_target_cells_repaired']}/{int(failed.sum())}"])
    fig, ax = plt.subplots(figsize=(13, 3.4))
    ax.axis("off")
    table = ax.table(cellText=table_rows, colLabels=["Complete route", "Length [km]", "Extra distance",
        "Passing hit bins", "Gain [pp]", "Target bins repaired"], loc="center",
        cellLoc="center", colWidths=[.29, .12, .13, .15, .1, .21])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(1, 2)
    for (r, col), cell in table.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor("#263e45" if r == 0 else ("#e9f3ee" if r == 2 else "#f0f1f2"))
        if r == 0:
            cell.set_text_props(color="white", weight="bold")
    ax.set_title("Case 1 | Is extra distance better spent locally or uniformly?", fontsize=15, pad=13)
    fig.text(.5, .03, f"All connections included. Dense/hybrid distance difference: {match:+.2f}%. "
             f"Screen station spacing: {step:g} m.\nNominal sonar and idealized reference motion; not qualified surface coverage or validated operational performance.",
             ha="center", fontsize=9)
    fig.subplots_adjust(left=.02, right=.98, top=.8, bottom=.23)
    fig.savefig(out/"case1_targeted_comparison_table.png", dpi=230)
    plt.close(fig)

    lines = ["CASE 1: GLOBAL PLUS TARGETED MULTIBEAM REPAIR", "", "Construction:",
        "The original global survey strips, their orientations and order are preserved.",
        f"Persistent finite failures at 0.25 and 0.125 m station spacing: {int(failed.sum())} DEM cells.",
        f"Search considers the {c['settings']['targeting']['maximum_candidate_patches']} largest clusters, six heading axes and both directions.",
        "A short isolated-strip multibeam model ranks candidate lines; it is not final-route evidence.",
        "Cheapest feasible insertions replace original connections; all added and removed connection costs count.",
        "A greedy unique-bin benefit/distance score selects at most one pass per cluster and original connection.",
        "A 25% extra complete planar-distance cap is a provisional study budget, not an operational constraint.",
        f"Selected {len(repairs['insertions'])} passes. The whole hybrid is then rescreened with continuous tilt.",
        "The denser baseline retains the global heading; spacing, phase and feasible order match complete length.",
        "It is selected by length error, not quality. No padding loops are inserted.",
        f"Dense minus hybrid distance difference: {match:+.3f}%.", "", "Results:"]
    for row in table_rows:
        lines.append(" | ".join(row))
    lines += ["Columns: route | km | extra distance | passing DEM hit bins | gain percentage points | repaired persistent target bins", "",
        "Numerical sensitivity (station step m; percent passing hit bins):"]
    lines += [json.dumps(s) for s in sensitivity]
    length_saving = 100*(1-rows["hybrid"]["complete_planar_length_m"]/rows["adaptive"]["complete_planar_length_m"])
    gap = rows["hybrid"]["joint_local_screen_pass_cell_pct"]-rows["dense"]["joint_local_screen_pass_cell_pct"]
    lines += ["", "Interpretation of this run:",
        f"Targeted additions improve the global screen score by {rows['hybrid']['pass_change_vs_global_percentage_points']:.2f} percentage points for {rows['hybrid']['length_increase_vs_global_pct']:.1f}% more complete planar distance.",
        f"The hybrid is {length_saving:.1f}% shorter than the current fully adaptive route, with essentially the same screen score.",
        f"Hybrid minus matched dense score: {gap:+.3f} percentage points. The distance match is approximate ({match:+.3f}% dense versus hybrid).",
        "The targeted/dense difference is much smaller than the observed sampling-density effect; this does not demonstrate meaningful superiority of targeting.",
        "Both lighter alternatives are worth retaining. This one-map, in-sample pilot does not justify a wholesale switch to either design.",
        f"The hybrid adds {rows['hybrid']['newly_passing_cells_vs_global']} passing bins and loses {rows['hybrid']['newly_failing_or_unscored_cells_vs_global']} previously passing bins; densification adds {rows['dense']['newly_passing_cells_vs_global']} and loses {rows['dense']['newly_failing_or_unscored_cells_vs_global']}.",
        "Next: stabilize numerical footprint coverage and pose sampling, then assess repair benefit per added distance across maps and budgets.",
        "", "Limitations:",
        "Compare targeted and dense designs at matched distance before claiming a benefit from targeting.",
        "The fully adaptive route has a separate, larger distance budget; it is a contextual benchmark.",
        "All results are in-sample tests on the same DEM used to propose repairs, not independent field validation.",
        "A hit-bin pass means one observation jointly meets footprint, local sampling and range gates.",
        "It does NOT establish complete coverage of a 0.5 m bin, 5 cm product resolution or 99% qualified surface coverage.",
        "Unknown terrain/poses are not filled or credited. A continuous full-mission ping clock is unavailable.",
        "Station-density changes include pose derivatives and continuous tilt resampling; convergence is not established.",
        "Some baseline passes can be lost after insertion because the tilt history and numerical station phase change.",
        "Local footprint axes use singular values of r P [beta_a e_a, beta_c e_c], P=I-d n^T/(n^T d).",
        "Along spacing includes heave, yaw and payload pitch; across spacing checks neighboring ray hits.",
        "The joint score is max(major/0.10, minor/0.05, along/0.05, across/0.05, 1/r, r/10), lengths in metres.",
        "Nominal widths remain 1 and 0.5 degrees across steering angles; 1024 beams, 5 Hz, no refraction/SNR model.",
        "Navigation/depth uncertainties, swept hull, execution dynamics and actual mission safety remain unverified.",
        "Complete 3-D distance/time cannot be inferred by substituting planar distance/speed outside terrain support.",
        "The planner is a bounded greedy heuristic, not an optimality claim; small/unsearched patches remain in the audit.", "",
        "Reproduce with offline_cpp/bin/python docs/scripts/run_case1_targeted_study.py; use a fresh output directory for construction.",
        "Use --stage evaluate or --stage report to reuse the frozen construction. Additional --step values test sampling sensitivity.",
        "The task specification, mission assumptions, original routes and earlier quality results were not changed."]
    (out/"RESULTS.txt").write_text("\n".join(lines)+"\n")
    report_inputs = [Path(__file__), *available, out/"repair_search.json", out/"repair_targets.npz",
        out/"hybrid_route.json", out/"dense_route.json", out/"construction_manifest.json",
        c["route_dir"]/"global_route.json", c["route_dir"]/"adaptive_route.json",
        *(Path(rows[name]["cell_screen_path"]) for name in NAMES)]
    save_json(out/"report_manifest.json", {"input_hashes": {str(p): digest(p) for p in report_inputs}})
    print(f"Saved figures and comparison: {out}", flush=True)
