"""Summarize stored numerical sensitivity cases without rerunning the planner."""

from pathlib import Path
import json

from case1_route_geometry import save_json, digest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    root = Path(__file__).resolve().parents[1]/"results/case1_t1_multibeam_screen"
    directories = [root, root/"station_0.25m", root/"station_0.125m"]
    runs = [json.loads((path/"comparison.json").read_text()) for path in directories]
    for directory in directories:
        manifest = json.loads((directory/"manifest.json").read_text())
        changed = [path for path, sha in manifest["input_hashes"].items() if digest(path) != sha]
        if changed:
            raise ValueError(f"Inputs/scripts changed after evaluation: {changed}")
    latest = runs[-1]
    g, a = latest["rows"]
    relative_length = a["complete_planar_length_m"]/g["complete_planar_length_m"]
    gain = a["joint_local_screen_pass_cell_pct"]-g["joint_local_screen_pass_cell_pct"]
    relative_efficiency = a["pass_cell_fraction_per_planar_km"]/g["pass_cell_fraction_per_planar_km"]
    common = latest["common_support"]
    table = [
        ["Complete planar length", f"{g['complete_planar_length_m']/1000:.2f} km", f"{a['complete_planar_length_m']/1000:.2f} km"],
        ["DEM cells with a joint passing hit", f"{g['joint_local_screen_pass_cell_pct']:.1f}%", f"{a['joint_local_screen_pass_cell_pct']:.1f}%"],
        ["Same screen, survey strips only", f"{g['survey_only_local_screen_pass_cell_pct']:.1f}%", f"{a['survey_only_local_screen_pass_cell_pct']:.1f}%"],
        ["Supported reference length", f"{g['supported_reference_planar_length_pct']:.1f}%", f"{a['supported_reference_planar_length_pct']:.1f}%"],
        ["Major footprint axis, P95*", f"{100*common['global_p95']['major_m']:.2f} cm", f"{100*common['adaptive_p95']['major_m']:.2f} cm"],
        ["Minor footprint axis, P95*", f"{100*common['global_p95']['minor_m']:.2f} cm", f"{100*common['adaptive_p95']['minor_m']:.2f} cm"],
        ["Local along-track spacing, P95*", f"{100*common['global_p95']['along_spacing_m']:.2f} cm", f"{100*common['adaptive_p95']['along_spacing_m']:.2f} cm"],
        ["Local across-track spacing, P95*", f"{100*common['global_p95']['across_spacing_m']:.2f} cm", f"{100*common['adaptive_p95']['across_spacing_m']:.2f} cm"],
        ["Incidence angle, P95*", f"{common['global_p95']['incidence_deg']:.1f} deg", f"{common['adaptive_p95']['incidence_deg']:.1f} deg"],
    ]
    fig, ax = plt.subplots(figsize=(11, 6.4))
    ax.axis("off")
    cells = ax.table(cellText=table, colLabels=["Metric", "Global", "Adaptive"], colWidths=[.58, .21, .21],
                     cellLoc="left", colLoc="left", bbox=[0, .16, 1, .72])
    cells.auto_set_font_size(False)
    cells.set_fontsize(11)
    for (row, col), cell in cells.get_celld().items():
        cell.set_edgecolor("#cccccc")
        if row == 0:
            cell.set_facecolor("#e7edf0")
            cell.set_text_props(weight="bold")
        elif row % 2 == 0:
            cell.set_facecolor("#f5f5f5")
    ax.set_title("Case 1 | Preliminary acoustic geometry versus complete planar cost\n"
                 f"Adaptive: +{100*(relative_length-1):.1f}% distance for +{gain:.1f} percentage points in the local screen", fontsize=14)
    ax.text(0, .12, "* P95 across common scored DEM cells, each using its best joint observation; not 95% accuracy.\n"
            "0.125 m evaluation stations, 0.5 m DEM bins. A passing hit does not qualify an entire cell.\n"
            "Exterior heights, actual ping timing, uncertainty and full Task 1 acceptance remain unassessed.",
            transform=ax.transAxes, va="top", fontsize=9)
    fig.tight_layout()
    fig.savefig(root/"case1_multibeam_comparison_table.png", dpi=210)
    plt.close(fig)
    sensitivity = [{"station_step_m": r["settings"]["station_step_m"],
                    **{s["design"]+"_local_pass_cell_pct": s["joint_local_screen_pass_cell_pct"] for s in r["rows"]}}
                   for r in runs]
    save_json(root/"numerical_sensitivity.json", {
        "cases": sensitivity, "numerical_convergence_established": False,
        "scope": "station_density_derivatives_and_preview_schedule_change_together_not_an_actual_ping_simulation",
        "complete_planar_length_increase_pct": 100*(relative_length-1),
        "finest_local_pass_cell_gain_percentage_points": gain,
        "finest_local_pass_cell_efficiency_change_pct": 100*(relative_efficiency-1),
        "interpretation": "Modest local geometry gain does not establish that 66 percent extra distance is justified. Compare a globally based route with targeted repair and a same-budget denser global baseline next.",
        "report_script_sha256": digest(Path(__file__))})
    lines = ["CASE 1 ACOUSTIC SCREEN: RESULTS", "", "Metric | Global | Adaptive", *[" | ".join(row) for row in table], "",
             f"Adaptive adds {100*(relative_length-1):.2f}% complete planar distance.",
             f"At the finest tested station spacing, the local passing-cell gain is {gain:.2f} percentage points.",
             f"Passing-cell fraction per complete planar kilometre changes by {100*(relative_efficiency-1):.1f}%.", "",
             "Numerical sensitivity (not established convergence):", *[str(item) for item in sensitivity], "",
             "Conclusion: this screen does not presently justify the full regional route for whole-AOI acoustic efficiency.",
             "The benefit could still matter for mandatory difficult targets; that requires local acceptance evidence.",
             "The regional survey-only score is lower; connections provide much of the complete-route improvement.",
             "Do not attribute that improvement to region headings alone or to better product accuracy.",
             "Next comparison: global route plus targeted repair of failing patches, and an equal-distance global baseline.", "",
             "Percentages describe DEM cells containing a passing modeled hit, NOT qualified surface coverage.",
             "Outside reference heights remain unknown; the global plan has more unevaluated exterior length.",
             "The 0.5 m DEM cannot validate 5 cm resolution, the 0.01 m2 gap limit or product uncertainty.",
             "See METHOD.txt for formulas, pose policy, numerical limits and reproduction commands."]
    (root/"RESULTS.txt").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
