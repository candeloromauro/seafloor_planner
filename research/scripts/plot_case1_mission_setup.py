"""Render the declared Case 1 gate and transit domain, without planning a route.

Reads the mission configuration and pinned terrain files. The local plane fit
screens the proposed gate only; it is not a sensor model or a clearance test.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "lass_plot_cache"))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon as PlotPolygon
import numpy as np
import rasterio
from rasterio.features import geometry_mask
from rasterio.warp import transform_geom
from shapely.geometry import Point, Polygon, mapping, shape


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mission", type=Path,
        default=Path(__file__).resolve().parents[1] / "missions/case1_t1_rov_lass.json",
    )
    args = parser.parse_args()
    mission_path = args.mission.resolve()
    mission = json.loads(mission_path.read_text())

    def resolve(value: str) -> Path:
        path = Path(value)
        return path if path.is_absolute() else (mission_path.parent / path).resolve()

    pose_report = json.loads(resolve(mission["evaluation"]["initial_pose_resolution"]["result_path"]).read_text())
    if (pose_report["mission_sha256"] != digest(mission_path)
            or pose_report["study_geometry_sha256"] != digest(resolve(mission["study_geometry"]["path"]))
            or not pose_report["stored_mission_pose_matches"]):
        raise ValueError("Initial-pose report is stale; resolve the study pose again")
    nominal_pose = pose_report["nominal"]

    # Refuse to draw a stale geometry against a changed source map.
    for section, field in [
        ("map", "prior_dem"), ("map", "analysis_dem"),
        ("map", "plot_context_dem"), ("target", "analysis_mask"),
    ]:
        path = resolve(mission[section][field + "_path"])
        if digest(path) != mission[section][field + "_sha256"]:
            raise ValueError(f"Source checksum mismatch: {path}")
    profile_path = resolve(mission["equipment_profile"]["path"])
    profile = json.loads(profile_path.read_text())
    if digest(profile_path) != mission["equipment_profile"]["sha256"]:
        raise ValueError("Equipment profile content changed")
    if profile["revision"] != mission["equipment_profile"]["revision"]:
        raise ValueError("Equipment profile revision changed")
    area_path = resolve(mission["target"]["aoi_geometry_path"])
    transit_path = resolve(mission["route"]["allowed_transit_geometry_path"])
    if area_path != transit_path:
        raise ValueError("This Case 1 pilot requires identical target and transit domains")
    feature = json.loads(area_path.read_text())["features"][0]
    provenance = feature["properties"]
    if digest(Path(provenance["source_path"])) != provenance["source_sha256"]:
        raise ValueError("Original Case 1 AOI changed")
    crs = mission["map"]["metric_planning_crs"]
    area = shape(transform_geom("EPSG:4326", crs, feature["geometry"]))
    original = Polygon(provenance["source_vertices_east_north_m"])
    if not area.is_valid or area.hausdorff_distance(original) > 1e-5:
        raise ValueError("Normalized polygon does not reproduce the original AOI")

    dem_path = resolve(mission["map"]["analysis_dem_path"])
    with rasterio.open(dem_path) as dataset:
        dem = dataset.read(1, masked=True).filled(np.nan)
        affine, bounds, resolution = dataset.transform, dataset.bounds, dataset.res
        if dataset.crs.to_string() != crs:
            raise ValueError("Analysis DEM does not use the planning CRS")
    with rasterio.open(resolve(mission["map"]["plot_context_dem_path"])) as dataset:
        if dataset.transform != affine or dataset.shape != dem.shape:
            raise ValueError("Context DEM is not aligned with the analysis DEM")
        context = dataset.read(1, masked=True).filled(np.nan)
    with rasterio.open(resolve(mission["target"]["analysis_mask_path"])) as dataset:
        if dataset.transform != affine or dataset.shape != dem.shape:
            raise ValueError("Analysis mask is not aligned with the DEM")
        analysis_mask = dataset.read(1) > 0

    route = mission["route"]
    if route["entry_pose"] != route["exit_pose"]:
        raise ValueError("This pilot requires the same start and finish pose")
    pose = route["entry_pose"]
    east, north = pose["easting_m"], pose["northing_m"]
    gate = Point(east, north)
    if not area.contains(gate):
        raise ValueError("Proposed gate is outside the permitted polygon")
    rows, cols = np.indices(dem.shape)
    xs = affine.c + (cols + 0.5) * affine.a
    ys = affine.f + (rows + 0.5) * affine.e
    inside = geometry_mask([mapping(area)], dem.shape, affine, invert=True)

    # This diagnostic uses metric offsets to avoid ill-conditioned UTM fitting.
    radius = route["gate_selection"]["diagnostic_plane_radius_m"]
    neighborhood = (xs - east) ** 2 + (ys - north) ** 2 <= radius ** 2
    fit_mask = neighborhood & inside & analysis_mask & np.isfinite(dem)
    if fit_mask.sum() < 3:
        raise ValueError("Insufficient terrain for local gate screening")
    design = np.column_stack((xs[fit_mask] - east, ys[fit_mask] - north,
                              np.ones(fit_mask.sum())))
    plane, _, rank, _ = np.linalg.lstsq(design, dem[fit_mask], rcond=None)
    if rank != 3:
        raise ValueError("Degenerate gate plane fit")
    boundary_distance = area.boundary.distance(gate)
    slope_deg = float(np.degrees(np.arctan(np.linalg.norm(plane[:2]))))
    diagnostic = {
        "mission_id": mission["mission_id"],
        "mission_sha256": digest(mission_path),
        "profile_sha256": digest(profile_path),
        "area_geojson_sha256": digest(area_path),
        "plot_script_sha256": digest(Path(__file__)),
        "status": "horizontal_map_screening_only_not_route_clearance_or_acceptance",
        "planning_crs": crs,
        "gate_east_north_m": [east, north],
        "heading_deg_clockwise_from_north": pose["heading_deg"],
        "gate_inside_transit_area": True,
        "gate_distance_to_boundary_m": boundary_distance,
        "polygon_projected_area_m2": area.area,
        "normalization_hausdorff_error_m": area.hausdorff_distance(original),
        "diagnostic_plane_radius_m": radius,
        "neighborhood_finite_analysis_fraction": float(fit_mask.sum() / neighborhood.sum()),
        "diagnostic_plane_slope_deg": slope_deg,
        "diagnostic_plane_fit_rms_m": float(np.sqrt(np.mean((design @ plane - dem[fit_mask]) ** 2))),
        "diagnostic_plane_elevation_at_gate_m": float(plane[2]),
        "analysis_dem_resolution_m": list(resolution),
        "versions": {"numpy": np.__version__, "rasterio": rasterio.__version__,
                     "matplotlib": matplotlib.__version__},
        "initial_virtual_pose": nominal_pose,
        "unresolved": ["installed_body_elevation_and_LASS_calibration", "mounting_and_hull_geometry",
                       "verified_measured_support", "vertical_datum", "route_feasibility"],
        "note": "Finite pipeline cells are not certified measured support. The plane fit is only a gate diagnostic, not the selected sensor normal estimator. No route has been generated or validated.",
    }

    origin = np.array(mission["evaluation"]["pilot_gate_map"]["plot_origin_east_north_m"])
    vertices = np.asarray(area.exterior.coords) - origin
    point = np.array([east, north]) - origin
    extent = [bounds.left - origin[0], bounds.right - origin[0],
              bounds.bottom - origin[1], bounds.top - origin[1]]
    values = dem[inside & np.isfinite(dem)]
    norm = Normalize(float(values.min()), float(values.max()))
    cmap = plt.get_cmap("viridis")
    # Shading is display-only: all diagnostics above use the unaltered DEM.
    shaded_input = np.where(np.isfinite(context), context, np.nanmedian(context))
    shade = LightSource(azdeg=315, altdeg=50).hillshade(
        shaded_input, dx=resolution[0], dy=resolution[1], vert_exag=1)
    rgb = cmap(norm(np.where(np.isfinite(dem), dem, np.nanmedian(values))))
    rgb[:, :, :3] *= (0.65 + 0.35 * shade[:, :, None])
    rgb[:, :, 3] = (inside & np.isfinite(dem)).astype(float)

    plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(11.6, 8.0), facecolor="white")
    ax = fig.add_axes([0.075, 0.22, 0.79, 0.66])
    ax.set_facecolor("#edf0f2")
    ax.imshow(np.ma.masked_invalid(context), extent=extent, cmap="Greys",
              alpha=0.10, interpolation="nearest", origin="upper")
    image = ax.imshow(rgb, extent=extent, interpolation="nearest", origin="upper")
    outline = PlotPolygon(vertices, closed=True, fill=False, edgecolor="#165c59", linewidth=1.8)
    ax.add_patch(outline)
    image.set_clip_path(outline)
    ax.scatter(*point, s=110, color="#d32f4f", edgecolor="white", linewidth=1.8, zorder=6)
    angle = np.radians(pose["heading_deg"])
    direction = 8 * np.array([np.sin(angle), np.cos(angle)])
    ax.annotate("", xy=point + direction, xytext=point,
                arrowprops={"arrowstyle": "-|>", "color": "#d32f4f", "lw": 2.2}, zorder=5)
    ax.annotate("Start / finish\nHeading north (0 deg)", xy=point, xytext=point + [-31, -1],
                ha="right", va="center", fontsize=11, color="#762036",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.94, "pad": 4},
                arrowprops={"arrowstyle": "-", "color": "#762036", "lw": 0.9}, zorder=7)
    xmin, ymin, xmax, ymax = area.bounds
    ax.set_xlim(xmin - origin[0] - 5, xmax - origin[0] + 5)
    ax.set_ylim(ymin - origin[1] - 5, ymax - origin[1] + 5)
    ax.set_aspect("equal")
    ax.set_xlabel("East [m]")
    ax.set_ylabel("North [m]")
    ax.tick_params(labelsize=10)
    ax.text(0.02, 0.96, "Grey exterior: excluded\nfrom survey and transit", transform=ax.transAxes,
            va="top", fontsize=10, color="#4c555a")
    legend = [Line2D([0], [0], color="#165c59", lw=1.8, label="Survey AOI = permitted study transit area"),
              Line2D([0], [0], marker="o", color="none", markerfacecolor="#d32f4f",
                     markeredgecolor="white", markersize=8, label="Agreed common start / finish (study)")]
    ax.legend(handles=legend, loc="lower left", fontsize=9, framealpha=0.95)
    cax = fig.add_axes([0.89, 0.35, 0.018, 0.39])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label("Terrain elevation [m]\nVertical datum unconfirmed", fontsize=10)
    cb.ax.tick_params(labelsize=9)
    fig.text(0.075, 0.945, "Case 1 | Mission area and common start / finish", fontsize=18, weight="bold")
    fig.text(0.075, 0.907, "ROV / LASS multibeam pilot   |   3 m standoff   |   0.20 m/s survey and transit", fontsize=11, color="#4c555a")
    fig.text(0.075, 0.145,
             f"Agreed gate: E {east:,.0f} m, N {north:,.0f} m ({crs})   |   {boundary_distance:.1f} m inside the boundary", fontsize=10)
    fig.text(0.075, 0.109,
             f"Axis origin: E {origin[0]:,.0f} m, N {origin[1]:,.0f} m. Local terrain slope: {slope_deg:.1f} deg ({radius:g} m-radius diagnostic fit).", fontsize=10)
    fig.text(0.075, 0.063,
             f"Virtual pose: z = {nominal_pose['body_reference_world_enu_m'][2]:.3f} m; LASS tilt = {nominal_pose['initial_lass_tilt_deg']:.2f} deg. Installed pose / hull clearance unconfirmed.",
             fontsize=10, color="#762036")
    outputs = mission["evaluation"]["pilot_gate_map"]
    figure_path = resolve(outputs["figure_path"])
    diagnostics_path = resolve(outputs["diagnostics_path"])
    figure_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure_path, dpi=240, facecolor="white")
    plt.close(fig)
    diagnostics_path.write_text(json.dumps(diagnostic, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"figure": str(figure_path), "diagnostics": str(diagnostics_path),
                      "boundary_distance_m": boundary_distance, "slope_deg": slope_deg}))


if __name__ == "__main__":
    main()
