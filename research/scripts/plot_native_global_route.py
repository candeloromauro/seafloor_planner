"""Draw an exported native global route. This is a viewer, not a route generator."""

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np
import rasterio
from rasterio.plot import plotting_extent
from rasterio.warp import transform_geom
from shapely.geometry import shape


def sample(curve):
    """Evaluate the exported analytic parameters without fitting a new turn."""
    a, b = np.array(curve["start"]), np.array(curve["end"])
    if curve["type"] == "stationary_yaw":
        return np.array([a])
    if curve["type"] == "straight":
        return np.array([a, b])
    if curve["type"] != "mirrored_fermat":
        raise ValueError(f"Unknown curve type {curve['type']!r}")
    u = np.linspace(0, curve["u_max"], 80)
    delta = np.sign(curve["turn_rad"]) * u**2
    def offset(angle):
        return (curve["scale_m"] * u[:, None]) * np.column_stack([np.cos(angle), np.sin(angle)])
    first = a + offset(curve["heading_rad"] + delta)
    second = b - offset(curve["heading_rad"] + curve["turn_rad"] - delta)
    return np.vstack([first, second[-2::-1]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("route", "polygon", "dem", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    data = json.loads(args.route.read_text())
    cfg = data["configuration"]
    polygon = args.polygon.read_bytes()
    if hashlib.sha256(polygon).hexdigest() != data["target_polygon_sha256"]:
        raise ValueError("Polygon is not the one used to generate this route")
    area = shape(transform_geom(cfg["polygon_crs"], data["metric_crs"],
                                json.loads(polygon)["features"][0]["geometry"]))
    permitted = area.buffer(cfg["maneuver_buffer_m"], resolution=32)
    origin = np.floor(np.array(permitted.bounds[:2]) / 10) * 10
    fig, ax = plt.subplots(figsize=(9, 6), layout="constrained")
    with rasterio.open(args.dem) as src:
        if src.crs != rasterio.crs.CRS.from_user_input(data["metric_crs"]):
            raise ValueError("DEM and native route must have the same projected CRS")
        dem = src.read(1, masked=True)
        extent = np.array(plotting_extent(src)) - np.repeat(origin, 2)
        ax.imshow(dem, extent=extent, cmap="Greys", alpha=0.48, interpolation="nearest")
    for geometry, label, color, style in [(area, "Survey boundary", "#383c3b", "-"),
                                           (permitted, "Maneuver limit", "#625d5a", "--")]:
        for i, ring in enumerate([geometry.exterior, *geometry.interiors]):
            x, y = (np.asarray(ring.coords)[:, :2] - origin).T
            ax.plot(x, y, color=color, ls=style, lw=0.9, label=label if i == 0 else None)
    for roles, label, color in [({"survey"}, "Survey strip", "#166e82"),
                                ({"transfer", "turn", "return"}, "Connection", "#a4461e")]:
        parts = [sample(p["curve"]) - origin for p in data["pieces"] if p["kind"] in roles]
        ax.add_collection(LineCollection(parts, colors=color, linewidths=1.15, label=label))
    gate = np.array([cfg["gate_east_m"], cfg["gate_north_m"]]) - origin
    pivots = [p["curve"]["start"] for p in data["pieces"] if p["curve"]["type"] == "stationary_yaw"]
    if pivots:
        ax.scatter(*(np.asarray(pivots) - origin).T, s=8, color="#933467", label="Stationary yaw", zorder=4)
    ax.scatter(*gate, marker="D", s=42, color="black", edgecolor="white", label="Start / finish", zorder=5)
    xmin, ymin, xmax, ymax = permitted.bounds
    ax.set(xlim=(xmin-origin[0]-3, xmax-origin[0]+3), ylim=(ymin-origin[1]-3, ymax-origin[1]+3),
           aspect="equal", xlabel="Local east [m]", ylabel="Local north [m]",
           title="Case 1: closed uniform survey")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False)
    fig.savefig(args.output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
