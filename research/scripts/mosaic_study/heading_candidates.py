"""Propose uniform line bearings from a projected study DEM; do not rank routes."""
import argparse
import json
from pathlib import Path

import numpy as np
import rasterio


def bearing(east, north):
    """Directed bearing in degrees clockwise from grid north."""
    return float(np.degrees(np.arctan2(east, north)) % 360)


def fit_axes(east, north, heights):
    """One sample per requested AOI cell. Unknown heights still count toward AOI shape."""
    xy = np.column_stack((east, north))
    if len(xy) < 3:
        raise ValueError("Need at least three AOI cells")
    centered = xy - xy.mean(axis=0)
    values, axes = np.linalg.eigh(centered.T @ centered)
    long_axis = None
    if not np.isclose(values[1], values[0]):
        long_axis = bearing(*axes[:, 1]) % 180

    known = np.isfinite(heights)
    result = dict(aoi_cells=len(xy), cells_with_elevation=int(known.sum()),
                  aoi_long_axis_deg=long_axis, dip_deg=None, downslope_deg=None,
                  fall_line_deg=None, contour_deg=None, plane_r2=None)
    if known.sum() < 3:
        return result
    positions = xy[known] - xy[known].mean(axis=0)
    z = heights[known] - heights[known].mean()
    gradient, _, rank, _ = np.linalg.lstsq(positions, z, rcond=None)
    if rank < 2:
        return result
    grade = np.linalg.norm(gradient)
    result["dip_deg"] = float(np.degrees(np.arctan(grade)))
    if np.dot(z, z) > 0:
        residual = z - positions @ gradient
        result["plane_r2"] = float(1 - np.dot(residual, residual) / np.dot(z, z))
    if grade > 1e-12:  # Numerical flatness, not a terrain-class threshold.
        downslope = bearing(*-gradient)
        result.update(downslope_deg=downslope, fall_line_deg=downslope % 180,
                      contour_deg=(downslope + 90) % 180)
    return result


def analyze(grid, reference=None):
    with rasterio.open(grid) as src:
        if (not src.crs or not src.crs.is_projected or
                not np.isclose(src.crs.linear_units_factor[1], 1)):
            raise ValueError("Expected a projected study grid in metres")
        if src.descriptions[:2] != ("elevation_m", "target_bin"):
            raise ValueError("Expected study grid bands elevation_m and target_bin")
        rows, cols = np.nonzero(src.read(2, masked=True).filled(0) > 0)
        east, north = src.transform * (cols + 0.5, rows + 0.5)
        heights = src.read(1, masked=True).astype(float).filled(np.nan)[rows, cols]
    result = fit_axes(east, north, heights)
    # Keep the uniform sweep even on sloping terrain: the product score need
    # not peak parallel to either the fitted fall line or the AOI's long axis.
    candidates = {}
    def add(angle, source):
        if angle is not None:
            axis = round(angle % 180, 3) % 180
            candidates.setdefault(axis, []).append(source)

    for angle in range(0, 180, 30):
        add(angle, "coarse_sweep")
    for key in ("fall_line_deg", "contour_deg", "aoi_long_axis_deg"):
        add(result[key], key)
    if reference is not None and not np.isfinite(reference):
        raise ValueError("Reference bearing must be finite")
    add(reference, "operator_reference")
    result["candidate_bearings"] = [dict(bearing_deg=a, sources=tags)
                                    for a, tags in sorted(candidates.items())]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grid", type=Path, help="Study screen_grid.tif (elevation and requested AOI)")
    parser.add_argument("--reference", type=float, help="Optional operator line bearing in degrees")
    args = parser.parse_args()
    print(json.dumps(analyze(args.grid, args.reference), indent=2, allow_nan=False))
