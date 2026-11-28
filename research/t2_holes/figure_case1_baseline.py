"""Four-panel figure of the Case 1 baseline: recorded dive, standard plan, clearance, holes.

Reads a result folder written by score_holes.py and the inputs it used.

    python3 research/t2_holes/figure_case1_baseline.py research/t2_holes/results_20261127
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import rasterio  # noqa: E402
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

RESEARCH = Path(__file__).resolve().parents[1]
INK, MUTED = "#191919", "#666666"
# Checked for colour-vision deficiencies as a set; do not swap single colours.
CLEAR, RISE, BEYOND, NO_MAP, SEEN = "#257de0", "#f2a600", "#dc3c3d", "#c9c9c9", "#cce3fd"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path)
    parser.add_argument("--data", type=Path, default=RESEARCH / "data/case1_t2_uniform")
    parser.add_argument("--dive-picture", type=Path,
                        default=RESEARCH / "data/dives/case1_recorded_track.png")
    args = parser.parse_args()
    summary = json.loads((args.result / "summary.json").read_text())
    with rasterio.open(args.data / "screen_grid.tif") as ds:
        z, t = ds.read(1).astype(float), ds.transform
    extent = [t.c, t.c + z.shape[1] * t.a, t.f - z.shape[0] * t.a, t.f]
    with rasterio.open(args.result / "clearance_classes_route_heading.tif") as ds:
        classes = ds.read(1)
    with rasterio.open(args.result / "holes.tif") as ds:
        planned, respected, hole_class, core = (ds.read(i) for i in (1, 2, 3, 4))
    stations = np.genfromtxt(args.data / "stations.csv", names=True, delimiter=",", dtype=None,
                             encoding="utf8")
    setting, route = summary["settings"], summary["route_clearance_pct_of_survey_length"]
    survey = np.flatnonzero(stations["kind"] == "survey")
    lines = np.split(survey, np.flatnonzero(np.diff(survey) > 1) + 1)
    # Lines are flown out of order; spacing is between neighbours on the ground.
    across = np.array([-np.sin(np.radians(setting["survey_heading_ccw_from_east_deg"])),
                       np.cos(np.radians(setting["survey_heading_ccw_from_east_deg"]))])
    offsets = sorted(np.mean(np.column_stack((stations["east_m"][line], stations["north_m"][line]))
                             @ across) for line in lines)
    spacing = np.median(np.diff(offsets))

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#c9c9c9",
                         "axes.linewidth": 0.6, "text.color": INK, "xtick.color": MUTED})
    fig, ax = plt.subplots(2, 2, figsize=(13.0, 9.2), dpi=200)
    fig.patch.set_facecolor("white")

    def frame(a, title):
        a.set_title(title, loc="left", fontsize=10.5, fontweight="bold")
        a.set_xlim(extent[0], extent[1])
        a.set_ylim(extent[2], extent[3])
        a.set_aspect("equal")
        a.set_xticks([])
        a.set_yticks([])
        a.plot([extent[1] - 30, extent[1] - 5], [extent[2] + 4, extent[2] + 4], color=INK, lw=2)
        a.text(extent[1] - 17.5, extent[2] + 5.5, "25 m", ha="center", va="bottom", fontsize=8)

    def note(a, y, text):
        a.text(0, y, text, transform=a.transAxes, color=MUTED, fontsize=8, va="top", linespacing=1.4)

    def legend(a, handles, columns):
        a.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.01, -0.005), ncol=columns,
                 frameon=False, fontsize=8, columnspacing=1.2, handlelength=1.2)

    a = ax[0, 0]
    if args.dive_picture.exists():
        a.imshow(plt.imread(args.dive_picture))
    a.set_axis_off()
    a.set_title("a  Recorded dive: the pilot took over at the boulder", loc="left", fontsize=10.5,
                fontweight="bold")
    note(a, -0.02, "Track figure supplied by Mauro. Not georeferenced to the other panels.")

    a = ax[0, 1]
    blues = LinearSegmentedColormap.from_list("depth", ["#0e3d7e", "#2370cd", "#84b9f3", "#cce3fd",
                                                        "#f4f9ff"])
    image = a.imshow(z, extent=extent, cmap=blues, interpolation="nearest")
    for line in lines:
        a.plot(stations["east_m"][line], stations["north_m"][line], color=INK, lw=0.45)
    frame(a, f"b  Standard plan on the map: {len(lines)} lines, {spacing:.0f} m apart, "
             f"{setting['standoff_m']:.0f} m standoff")
    bar = fig.colorbar(image, cax=a.inset_axes([0.0, -0.075, 0.5, 0.028]), orientation="horizontal")
    bar.outline.set_visible(False)
    bar.set_ticks([-1220, -1215, -1210])
    bar.ax.tick_params(labelsize=7.5, length=2)
    a.text(0.52, -0.061, "Seabed elevation (m)", transform=a.transAxes, color=MUTED, fontsize=8,
           va="center")

    a = ax[1, 0]
    code = np.select([classes == 0, classes == 1, classes == 2, classes == 3], [1, 2, 3, 4], 0)
    a.imshow(code, extent=extent, cmap=ListedColormap(["#ffffff", CLEAR, RISE, BEYOND, NO_MAP]),
             norm=BoundaryNorm(np.arange(-0.5, 5.5), 5), interpolation="nearest")
    frame(a, f"c  Predicted for that plan: can the ROV hold {setting['standoff_m']:.0f} m?")
    legend(a, [Patch(fc=CLEAR, label=f"clear at {setting['standoff_m']:.0f} m"),
               Patch(fc=RISE, label="must rise, camera still usable"),
               Patch(fc=BEYOND, label="must rise beyond camera range"),
               Patch(fc=NO_MAP, label="map cannot tell")], 2)
    note(a, -0.135, f"ROV box, margins {setting['margin_horizontal_m']:.1f} m horizontal and "
         f"{setting['margin_vertical_m']:.1f} m vertical, heading along the lines.\n"
         f"Along the planned lines: {route['clear_at_standoff']:.0f}% clear, "
         f"{route['must_rise_camera_usable']:.0f}% must rise, "
         f"{route['must_rise_beyond_camera_range']:.0f}% beyond camera range, "
         f"{route['map_cannot_tell']:.0f}% unknown.")

    a = ax[1, 1]
    inside = planned >= 0
    cover = np.zeros(planned.shape, dtype=int)
    cover[inside] = 1
    cover[inside & (respected == 0)] = 2
    cover[inside & (planned == 0)] = 3
    cover[inside & (hole_class == 3)] = 4
    a.imshow(cover, extent=extent, cmap=ListedColormap(["#ffffff", SEEN, RISE, BEYOND, NO_MAP]),
             norm=BoundaryNorm(np.arange(-0.5, 5.5), 5), interpolation="nearest")
    a.contour(np.linspace(extent[0], extent[1], core.shape[1]),
              np.linspace(extent[3], extent[2], core.shape[0]), (core > 0).astype(float),
              levels=[0.5], colors=[INK], linewidths=0.9)
    frame(a, "d  Predicted for that plan: where the camera leaves holes")
    legend(a, [Patch(fc=SEEN, label="usable image"),
               Patch(fc=BEYOND, label="hole even if the ROV held 3 m everywhere"),
               Patch(fc=RISE, label="hole once the ROV keeps its margins"),
               Patch(fc=NO_MAP, label="map has no surface here"),
               Line2D([0], [0], color=INK, lw=0.9, label="boulder core")], 2)
    plan, kept = summary["as_planned"], summary["margins_respected"]
    note(a, -0.185, "Usable means in range, not hidden, sharp, and at least "
         f"{setting['pixels_across_feature']} pixels on 1 cm.\n"
         f"Holes on mapped seabed: {plan['hole_pct']:.1f}% of the area if the ROV held 3 m "
         f"everywhere,\n{kept['hole_pct']:.1f}% once it keeps its margins. "
         f"On the boulder core: {plan['feature_core']['no_image_pct']:.0f}% and "
         f"{kept['feature_core']['no_image_pct']:.0f}% without a usable image.")

    fig.suptitle("Case 1: scored on the measured map, the standard plan fails at the boulder, "
                 "where the pilot took over", x=0.012, y=0.985, ha="left", fontsize=12.5,
                 fontweight="bold")
    fig.text(0.012, 0.948, "Panels b to d are a hindcast on the measured 0.5 m map. Whether a map "
             "showing the boulder existed before the dive is an open question.", color=MUTED,
             fontsize=8.5, va="top")
    fig.subplots_adjust(left=0.012, right=0.988, top=0.895, bottom=0.125, wspace=0.05, hspace=0.3)
    out = args.result / "case1_baseline.png"
    fig.savefig(out, facecolor="white")
    print(out)


if __name__ == "__main__":
    main()
