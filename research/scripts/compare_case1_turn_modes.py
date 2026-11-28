"""Run the three uniform turn modes on one fixed Case 1 mission and compare them."""

import argparse
import csv
import json
from pathlib import Path
import subprocess

from plot_native_global_route import sample
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import rasterio
from rasterio.plot import plotting_extent
from rasterio.warp import transform_geom
from shapely.geometry import shape


MODES = {"planner_selected": "Planner-selected order", "adjacent_pivot": "Adjacent: stop and pivot",
         "adjacent_wide": "Adjacent: continuous turn"}


def survey_segments(route):
    """Canonical endpoints; reversing traversal is not a change of survey geometry."""
    return sorted(tuple(sorted((tuple(p["curve"]["start"]), tuple(p["curve"]["end"]))))
                  for p in route["pieces"] if p["kind"] == "survey")


def draw(routes, dem_path, polygon_path, output):
    ref = routes["planner_selected"]
    config = ref["configuration"]
    geo = json.loads(polygon_path.read_text())["features"][0]["geometry"]
    aoi = shape(transform_geom(config["polygon_crs"], ref["metric_crs"], geo))
    permit = aoi.buffer(config["maneuver_buffer_m"], resolution=32)
    origin = np.floor(np.array(permit.bounds[:2]) / 10) * 10
    box = np.array(permit.bounds) - np.tile(origin, 2)
    gate = np.array([config["gate_east_m"], config["gate_north_m"]]) - origin
    with rasterio.open(dem_path) as src:
        if src.crs != rasterio.crs.CRS.from_user_input(ref["metric_crs"]):
            raise ValueError("The DEM and route must use the same projected CRS")
        dem = src.read(1, masked=True)
        extent = np.array(plotting_extent(src)) - np.repeat(origin, 2)

    # Use the same location in all three details: a central lane's turnaround.
    strips = [p["curve"] for p in routes["adjacent_wide"]["pieces"] if p["kind"] == "survey"]
    i = len(strips) // 2
    center = (np.array(strips[i]["end"]) + strips[i+1]["start"]) / 2 - origin
    half = max(3*config["survey_spacing_m"], 5*config["min_turn_radius_m"])
    colors = {"survey": "#146780", "move": "#b44d1d", "pivot": "#812454"}
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.4), layout="constrained",
                             gridspec_kw={"height_ratios": [1.45, 1]})
    for col, (mode, title) in enumerate(MODES.items()):
        route = routes[mode]
        groups = {"move": [], "survey": [], "pivot": []}
        for p in route["pieces"]:
            c = p["curve"]
            key = "pivot" if c["type"] == "stationary_yaw" else "survey" if p["kind"] == "survey" else "move"
            groups[key].append(sample(c) - origin)
        for row, ax in enumerate(axes[:, col]):
            ax.imshow(dem, extent=extent, cmap="Greys", alpha=.32, interpolation="nearest")
            for geom, style in [(aoi, "-"), (permit, "--")]:
                ax.plot(*(np.array(geom.exterior.coords)[:, :2] - origin).T, style, color=".38", lw=.8)
            for k in ("survey", "move"):
                ax.add_collection(LineCollection(groups[k], colors=colors[k], linewidths=.95 if row==0 else 1.5))
            if groups["pivot"]:
                ax.scatter(*np.vstack(groups["pivot"]).T, color=colors["pivot"], s=7 if row==0 else 15, zorder=4)
            ax.scatter(*gate, marker="D", color="black", edgecolor="white", linewidth=.6, s=32, zorder=5)
            if row==0:
                ax.set(xlim=(box[0]-2,box[2]+2), ylim=(box[1]-2,box[3]+2), title=title)
                ax.add_patch(Rectangle(center-half,2*half,2*half,fill=False,edgecolor=".2",ls=":",lw=1.2))
            else:
                ax.set(xlim=(center[0]-half,center[0]+half), ylim=(center[1]-half,center[1]+half),
                       xlabel="Local east [m]")
            if col==0:
                ax.set_ylabel("Local north [m]")
            ax.set_aspect("equal")
    handles = [Line2D([],[],color=colors["survey"],label="Survey"),
               Line2D([],[],color=colors["move"],label="Moving connection"),
               Line2D([],[],marker=".",ls="none",color=colors["pivot"],label="Stationary yaw"),
               Line2D([],[],marker="D",ls="none",color="black",label="Start / finish"),
               Line2D([],[],color=".38",label="Survey boundary"),
               Line2D([],[],ls="--",color=".38",label="Maneuver limit")]
    fig.legend(handles=handles, ncol=6, loc="outside lower center", frameon=False)
    fig.savefig(output, dpi=190, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("planner", type=Path, help="Standalone C++ project with a built global_route")
    parser.add_argument("output", type=Path, help="New output directory")
    args = parser.parse_args()
    project, output = args.planner.resolve(), args.output.resolve()
    mission = project/"config/cases/Case1/global_route.jsonc"
    output.mkdir(parents=True, exist_ok=False)
    routes, rows = {}, []
    for mode in MODES:
        dest = output/mode
        subprocess.run([project/"build/routing/global_route", "--config", mission, "--turn-mode", mode,
                        "--output", dest], check=True)
        r = routes[mode] = json.loads((dest/"global_route.json").read_text())
        if survey_segments(r) != survey_segments(routes["planner_selected"]):
            raise ValueError("Turn mode changed the clipped survey lines")
        ck = r["planar_checks"]
        survey, total = r["length_by_kind_m"]["survey"], r["complete_planar_length_m"]
        rows.append({"mode": mode, "survey_segments": r["survey_strip_count"], "survey_m": survey,
                     "moving_connection_m": total-survey, "total_moving_m": total,
                     "stationary_yaws": r["stationary_yaw_count"], "stationary_yaw_abs_deg": r["stationary_yaw_abs_deg"],
                     "estimated_stationary_yaw_s": r["stationary_yaw_estimated_s"],
                     "moving_min_radius_m": ck["minimum_horizontal_radius_m"],
                     "outside_maneuver_area_m": ck["outside_permitted_transit_length_m"]})
    with (output/"comparison.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    draw(routes, project/"examples/Case1/simplified.tif", project/"examples/Case1/mission_aoi.geojson",
         output/"route_comparison.png")


if __name__ == "__main__":
    main()
