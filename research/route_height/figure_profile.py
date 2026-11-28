"""Height profile of one survey line from a check_route_height.py run.

    python3 research/route_height/figure_profile.py research/route_height/my_run

Draws the line with the deepest breach of the margins (or --north) for one grade
limit: seabed below the sensor, highest seabed under the vehicle box, the lowest
sensor height that keeps the margins, the standard plan and the planned height.
Writes line_profile.png into the run folder.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
BLUE, PALE_BLUE, RED, GREY = "#257de0", "#cce3fd", "#dc3c3d", "#c9c9c9"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("run", type=Path)
    parser.add_argument("--grade", default="1", help="grade folder to draw, e.g. 0.5")
    parser.add_argument("--north", type=float, help="northing of the survey line [m]")
    parser.add_argument("--window", type=float, default=64.0, help="length drawn [m]")
    args = parser.parse_args()

    table = pd.read_csv(args.run / f"grade_{args.grade}" / "stations_height.csv",
                        keep_default_na=False, na_values=["nan", "-nan"])
    survey = table[table["kind"] == "survey"]
    breach = survey["floor_m"] - survey["nominal_m"]
    north = args.north if args.north is not None else survey.loc[breach.idxmax(), "north_m"]
    line = survey[np.abs(survey["north_m"] - north) < 1e-6].sort_values("east_m")
    if line.empty:
        raise SystemExit(f"No survey line at north {north}")
    worst = line.loc[(line["floor_m"] - line["nominal_m"]).idxmax(), "east_m"]
    line = line[np.abs(line["east_m"] - worst) <= args.window / 2]
    origin = np.floor(line["east_m"].min())
    x = line["east_m"].to_numpy() - origin
    westward = np.cos(line["heading_rad"].iloc[0]) < 0

    seabed, highest = line["seabed_m"].to_numpy(), line["highest_m"].to_numpy()
    floor, nominal = line["floor_m"].to_numpy(), line["nominal_m"].to_numpy()
    height, state = line["height_m"].to_numpy(), line["state"].to_numpy()
    low = np.floor(np.nanmin(seabed)) - 1.0
    top = np.ceil(np.nanmax(height)) + 1.5

    plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
    figure, (axis, strip) = plt.subplots(
        2, 1, figsize=(11, 4.9), sharex=True, gridspec_kw=dict(height_ratios=[14, 1], hspace=0.06))
    axis.fill_between(x, low, seabed, color=GREY, alpha=0.55, linewidth=0)
    axis.plot(x, seabed, color=MUTED, linewidth=1.0)
    axis.plot(x, highest, color=MUTED, linewidth=1.0, linestyle=(0, (4, 2)))
    axis.plot(x, floor, color=RED, linewidth=2.0)
    axis.plot(x, nominal, color=INK, linewidth=2.0)
    axis.plot(x, height, color=BLUE, linewidth=2.6)
    axis.set_aspect("equal")
    axis.set_ylim(low, top)
    axis.set_xlim(x.min(), x.max())
    axis.set_ylabel("Elevation (m)")
    axis.grid(color=GRID, linewidth=0.6)
    axis.set_axisbelow(True)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)

    # The upper corner away from the feature is empty: the line legend goes there.
    corner = "upper right" if x[np.nanargmax(floor)] < x.mean() else "upper left"
    axis.legend(handles=[
        Line2D([], [], color=BLUE, linewidth=2.6, label="planned height of the sensor"),
        Line2D([], [], color=INK, linewidth=2.0, label="standard plan: 3 m along the sensor axis"),
        Line2D([], [], color=RED, linewidth=2.0, label="lowest height that keeps the margins"),
        Line2D([], [], color=MUTED, linewidth=1.0, linestyle=(0, (4, 2)),
               label="highest seabed under the vehicle box"),
        Patch(facecolor=GREY, alpha=0.55, edgecolor=MUTED, label="seabed below the sensor")],
        loc=corner, frameon=False, fontsize=8.5, labelcolor=INK, borderaxespad=0.2)
    arrow_at = 0.04 if corner == "upper right" else 0.80
    axis.annotate("", xy=(arrow_at if westward else arrow_at + 0.06, 0.93),
                  xytext=(arrow_at + 0.06 if westward else arrow_at, 0.93),
                  xycoords="axes fraction", arrowprops=dict(arrowstyle="->", color=MUTED))
    axis.text(arrow_at + 0.07, 0.93, "ROV travels " + ("west" if westward else "east"),
              color=MUTED, transform=axis.transAxes, va="center", fontsize=8.5)

    colours = {"nominal": GREY, "lifted": PALE_BLUE, "beyond_range": BLUE,
               "unknown": "#ffffff", "no_pose": "#ffffff"}
    step = float(np.median(np.diff(x)))
    for name, colour in colours.items():
        mask = state == name
        strip.bar(x[mask], 1.0, width=step, color=colour, linewidth=0, align="center")
    strip.set_ylim(0, 1)
    strip.set_yticks([])
    strip.set_xlabel(f"Distance along the line (m east of easting {origin:.0f}), "
                     f"northing {north:.1f}")
    for side in ("top", "right", "left"):
        strip.spines[side].set_visible(False)
    strip.legend(handles=[Patch(facecolor=GREY, label="at the standard height"),
                          Patch(facecolor=PALE_BLUE, label="lifted, camera still in range"),
                          Patch(facecolor=BLUE, label="lifted beyond the camera range"),
                          Patch(facecolor="#ffffff", edgecolor=MUTED, label="map cannot tell")],
                 loc="upper center", bbox_to_anchor=(0.5, -2.9), ncol=4, frameon=False, fontsize=8.5)
    lifted = float(np.isin(state, ["lifted", "beyond_range"]).sum() * step)
    beyond = float((state == "beyond_range").sum() * step)
    figure.suptitle(
        "Case 1, one line of the standard plan across the boulder: where the plan needs height\n"
        f"Climb limit {args.grade} m per m. Lifted on {lifted:.0f} m of the {np.ptp(x):.0f} m shown, "
        f"{beyond:.0f} m of it beyond the camera range. Provisional vehicle box and margins.",
        x=0.065, ha="left", fontsize=10, color=INK)
    figure.subplots_adjust(left=0.065, right=0.985, top=0.87, bottom=0.21)
    out = args.run / "line_profile.png"
    figure.savefig(out, dpi=200, facecolor="white")
    print("written:", out)


if __name__ == "__main__":
    main()
