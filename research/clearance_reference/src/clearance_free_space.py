"""Clearance-feasible free space and product feasibility from a prior DEM.

For a level vehicle whose body is a box, a pose keeps the required margin if
and only if the sensor reference is at or above

    floor(x, y, psi) = max_{u in R_psi} z((x, y) + u) + b + m_v

where R_psi is the box footprint inflated by the horizontal margin and rotated
to heading psi, b is the depth of the box bottom below the sensor reference and
m_v the vertical margin. The maximum is a grey-scale dilation of the DEM. Where
the footprint overhangs unsupported cells the floor is UNKNOWN, never assumed.

Conventions
-----------
* Rasters are north-up: row 0 is the northern edge, column 0 the western edge.
* Heading is the direction of the body x axis (forward), in radians
  counterclockwise from grid East. A box centred on the sensor reference gives
  the same result for psi and psi + pi.
* Elevations are metres, positive up. Heights returned here are elevations of
  the sensor reference, not altitudes.
* Body pitch and roll are not modelled: the box is level. This is exact for the
  ROV study model and a simplification for a pitching vehicle.

This is a static, per-pose geometric screen. It is a necessary condition for a
route, not a certificate for the swept motion, navigation error or terrain
absent from the DEM.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter, minimum_filter

NOMINAL, LIFTABLE, UNREACHABLE, UNKNOWN, OUTSIDE = 0, 1, 2, 3, -1
CLASS_NAMES = {NOMINAL: "nominal", LIFTABLE: "liftable",
               UNREACHABLE: "unreachable_overhead", UNKNOWN: "unknown"}


@dataclass(frozen=True)
class BoxEnvelope:
    """Level box around vehicle and payload, relative to the sensor reference.

    `forward` and `starboard` locate the box centre from the sensor reference in
    the body frame. `bottom_below_sensor` is positive when the box extends below
    the sensor reference.
    """

    length: float
    width: float
    bottom_below_sensor: float
    forward: float = 0.0
    starboard: float = 0.0

    def __post_init__(self):
        if self.length <= 0 or self.width <= 0:
            raise ValueError("Box length and width must be positive")

    @classmethod
    def from_equipment_json(cls, path: Path) -> "BoxEnvelope":
        """Read a `planning_box_envelope` file (x forward, y starboard, z down)."""
        obj = json.loads(Path(path).read_text())
        if obj.get("kind") != "planning_box_envelope" or obj.get("shape") != "box":
            raise ValueError(f"{path} is not a planning box envelope")
        cx, cy, cz = (float(v) for v in obj["center_m"]["value"])
        length, width, height = (float(v) for v in obj["size_xyz_m"]["value"])
        return cls(length, width, cz + height / 2.0, cx, cy)


@dataclass(frozen=True)
class Margins:
    """Clearance margins in metres, applied once to the box faces."""

    horizontal: float
    vertical: float

    def __post_init__(self):
        if self.horizontal < 0 or self.vertical < 0:
            raise ValueError("Margins cannot be negative")


def footprint_offsets(envelope: BoxEnvelope, margins: Margins, heading: float,
                      cell: float, support: str = "bilinear") -> np.ndarray:
    """Boolean structuring element of DEM nodes under the inflated box.

    The array is centred on the sensor reference; index [r, c] is the node at
    world offset (east, north) = ((c - c0) * cell, (r0 - r) * cell).

    support="nodal" keeps nodes whose centre lies inside the rectangle.
    support="bilinear" also keeps every node of each bilinear patch the
    rectangle touches, so the maximum bounds the bilinear surface from above.
    """
    if support not in ("nodal", "bilinear"):
        raise ValueError("support must be 'nodal' or 'bilinear'")
    if cell <= 0:
        raise ValueError("cell must be positive")
    a = envelope.length / 2.0 + margins.horizontal
    b = envelope.width / 2.0 + margins.horizontal
    cos, sin = np.cos(heading), np.sin(heading)
    # Box centre in world offsets (starboard is to the right of forward).
    cx = envelope.forward * cos + envelope.starboard * sin
    cy = envelope.forward * sin - envelope.starboard * cos
    pad = cell if support == "bilinear" else 0.0
    reach = np.hypot(a, b) + np.hypot(cx, cy) + pad
    n = int(np.ceil(reach / cell)) + 1
    idx = np.arange(-n, n + 1)
    east, north = np.meshgrid(idx * cell, -idx * cell)
    dx, dy = east - cx, north - cy
    u, v = dx * cos + dy * sin, -dx * sin + dy * cos
    tol = 1e-9
    acos, asin = abs(cos), abs(sin)
    # Separating-axis test between the rotated rectangle and an axis-aligned
    # square of half-side `pad` centred on each node.
    inside = ((np.abs(u) <= a + pad * (acos + asin) + tol)
              & (np.abs(v) <= b + pad * (acos + asin) + tol)
              & (np.abs(dx) <= a * acos + b * asin + pad + tol)
              & (np.abs(dy) <= a * asin + b * acos + pad + tol))
    return inside


def clearance_floor(z: np.ndarray, valid: np.ndarray, cell: float,
                    envelope: BoxEnvelope, margins: Margins, heading: float,
                    support: str = "bilinear") -> tuple[np.ndarray, np.ndarray]:
    """Lowest admissible sensor elevation per cell, and where it is known.

    Returns (floor, known). `known` is False where the cell itself is invalid
    or the inflated box overhangs invalid cells or the raster edge; the floor
    there is NaN.
    """
    z = np.asarray(z, dtype=float)
    valid = np.asarray(valid, dtype=bool) & np.isfinite(z)
    foot = footprint_offsets(envelope, margins, heading, cell, support)
    # scipy takes the neighbourhood input[i + k - centre]; a node at footprint
    # index [k, l] is the terrain under the box when the sensor is at [i, j].
    highest = maximum_filter(np.where(valid, z, -np.inf), footprint=foot,
                             mode="constant", cval=-np.inf)
    supported = minimum_filter(valid.astype(np.uint8), footprint=foot,
                               mode="constant", cval=0).astype(bool)
    known = valid & supported
    floor = np.where(known, highest + envelope.bottom_below_sensor + margins.vertical, np.nan)
    return floor, known


def required_lift(floor: np.ndarray, z: np.ndarray, nominal_standoff: float) -> np.ndarray:
    """Height the sensor must gain above z + nominal_standoff; NaN where unknown."""
    return np.maximum(0.0, floor - (np.asarray(z, dtype=float) + nominal_standoff))


def classify(lift: np.ndarray, known: np.ndarray, valid: np.ndarray,
             nominal_standoff: float, max_range: float) -> np.ndarray:
    """Feasibility class per cell for one product with a vertical range ceiling.

    nominal: the nominal standoff is clear. liftable: clear only above nominal,
    still within max_range. unreachable_overhead: no clear height within
    max_range. unknown: the DEM does not support the whole box. Cells outside
    the valid map are OUTSIDE.
    """
    if max_range < nominal_standoff:
        raise ValueError("max_range must be at least the nominal standoff")
    headroom = max_range - nominal_standoff
    out = np.full(lift.shape, OUTSIDE, dtype=np.int8)
    out[valid & ~known] = UNKNOWN
    out[known & (lift <= 0)] = NOMINAL
    out[known & (lift > 0) & (lift <= headroom + 1e-9)] = LIFTABLE
    out[known & (lift > headroom + 1e-9)] = UNREACHABLE
    return out


def critical_slope(envelope: BoxEnvelope, margins: Margins, nominal_standoff: float,
                   delta: float) -> float:
    """Steepest plane (radians) on which the nominal standoff keeps the margin.

    `delta` is the angle between heading and the upslope direction. Valid for a
    box centred on the sensor reference and a vertical standoff.
    """
    if envelope.forward or envelope.starboard:
        raise ValueError("The closed form assumes a box centred on the sensor reference")
    a = envelope.length / 2.0 + margins.horizontal
    b = envelope.width / 2.0 + margins.horizontal
    reserve = nominal_standoff - envelope.bottom_below_sensor - margins.vertical
    if reserve <= 0:
        return 0.0
    return float(np.arctan(reserve / (a * abs(np.cos(delta)) + b * abs(np.sin(delta)))))


def max_range_from_pixel(feature_width: float, pixels_across: float,
                         gsd_at_reference: float, reference_range: float) -> float:
    """Largest camera range that still puts `pixels_across` on `feature_width`.

    `gsd_at_reference` is the ground sampling distance at `reference_range` for a
    surface facing the camera; all lengths in metres.
    """
    return reference_range * (feature_width / pixels_across) / gsd_at_reference


def max_range_from_beam(footprint_limit_along: float, footprint_limit_across: float,
                        beamwidth_along_deg: float, beamwidth_across_deg: float) -> float:
    """Largest nadir range at which both beam footprint axes meet their limits.

    Uses the unsteered beam on a surface normal to it, so it is optimistic for
    outer beams and inclined terrain.
    """
    return min(footprint_limit_along / np.tan(np.radians(beamwidth_along_deg)),
               footprint_limit_across / np.tan(np.radians(beamwidth_across_deg)))


def feasibility_over_headings(z: np.ndarray, valid: np.ndarray, cell: float,
                              envelope: BoxEnvelope, margins: Margins,
                              nominal_standoff: float, max_range: float,
                              headings: np.ndarray, support: str = "bilinear") -> dict:
    """Lift and feasibility for each heading, plus the per-cell best heading.

    Fractions use two denominators: `of_valid` (every valid cell) and
    `of_known` (cells where the DEM supports the box at that heading).
    """
    valid = np.asarray(valid, dtype=bool) & np.isfinite(z)
    n_valid = int(valid.sum())
    if n_valid == 0:
        raise ValueError("The DEM has no valid cells")
    lifts, knowns, rows = [], [], []
    for heading in headings:
        floor, known = clearance_floor(z, valid, cell, envelope, margins, heading, support)
        lift = required_lift(floor, z, nominal_standoff)
        classes = classify(lift, known, valid, nominal_standoff, max_range)
        n_known = int(known.sum())
        row = {"heading_deg": round(float(np.degrees(heading)), 6), "known_cells": n_known,
               "max_lift_m": float(np.nanmax(lift)) if n_known else None}
        for code, name in CLASS_NAMES.items():
            count = int((classes == code).sum())
            row[f"{name}_of_valid"] = count / n_valid
            if code != UNKNOWN:
                row[f"{name}_of_known"] = count / n_known if n_known else None
        rows.append(row)
        lifts.append(lift)
        knowns.append(known)
    lifts, knowns = np.array(lifts), np.array(knowns)
    any_known = knowns.any(axis=0)
    best_lift = np.where(any_known, np.min(np.where(knowns, lifts, np.inf), axis=0), np.nan)
    best_classes = classify(best_lift, any_known, valid, nominal_standoff, max_range)
    best_index = max(range(len(rows)), key=lambda i: (rows[i]["nominal_of_valid"],
                                                       -rows[i]["unreachable_overhead_of_valid"]))
    per_cell = {f"{name}_of_valid": int((best_classes == code).sum()) / n_valid
                for code, name in CLASS_NAMES.items()}
    return {"headings": rows, "best_fixed_heading_index": best_index,
            "per_cell_best_heading": per_cell, "valid_cells": n_valid,
            "lift": lifts, "known": knowns, "best_lift": best_lift,
            "best_classes": best_classes}


def _read_dem(path: Path) -> tuple[np.ndarray, np.ndarray, float, dict]:
    import rasterio

    with rasterio.open(path) as src:
        z = src.read(1).astype(float)
        if src.crs is None or not src.crs.is_projected:
            raise ValueError("The DEM must use a projected metric CRS")
        if not np.isclose(abs(src.transform.a), abs(src.transform.e)) or src.transform.b or src.transform.d:
            raise ValueError("The DEM must be north-up with square cells")
        if src.nodata is not None:
            z[z == src.nodata] = np.nan
        profile = src.profile
        cell = abs(src.transform.a)
    return z, np.isfinite(z), cell, profile


def _write(path: Path, values: np.ndarray, profile: dict, dtype: str, nodata) -> None:
    import rasterio

    profile = {**profile, "driver": "GTiff", "count": 1, "dtype": dtype, "nodata": nodata,
               "compress": "deflate"}
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(values.astype(dtype), 1)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--dem", type=Path, required=True, help="Projected, north-up GeoTIFF in metres")
    parser.add_argument("--envelope", type=Path, required=True, help="planning_box_envelope JSON")
    parser.add_argument("--margin-horizontal", type=float, required=True)
    parser.add_argument("--margin-vertical", type=float, required=True)
    parser.add_argument("--standoff", type=float, required=True, help="Nominal vertical standoff (m)")
    parser.add_argument("--max-range", type=float, required=True, help="Product range ceiling (m)")
    parser.add_argument("--heading-step", type=float, default=15.0, help="Degrees, over [0, 180)")
    parser.add_argument("--support", choices=("bilinear", "nodal"), default="bilinear")
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    args = parser.parse_args(argv)

    args.output.mkdir(parents=True, exist_ok=False)
    z, valid, cell, profile = _read_dem(args.dem)
    envelope = BoxEnvelope.from_equipment_json(args.envelope)
    margins = Margins(args.margin_horizontal, args.margin_vertical)
    headings = np.radians(np.arange(0.0, 180.0, args.heading_step))
    result = feasibility_over_headings(z, valid, cell, envelope, margins, args.standoff,
                                       args.max_range, headings, args.support)
    best = result["best_fixed_heading_index"]
    known = result["known"][best]
    lift = result["lift"][best]
    _write(args.output / "lift_best_fixed_heading.tif", np.where(known, lift, -9999.0), profile, "float32", -9999.0)
    _write(args.output / "classes_best_fixed_heading.tif",
           classify(lift, known, valid, args.standoff, args.max_range), profile, "int8", OUTSIDE)
    _write(args.output / "classes_per_cell_best_heading.tif", result["best_classes"], profile, "int8", OUTSIDE)
    summary = {
        "dem": str(args.dem), "cell_m": cell,
        "envelope": envelope.__dict__, "margins": margins.__dict__,
        "nominal_standoff_m": args.standoff, "max_range_m": args.max_range,
        "support": args.support, "heading_convention": "degrees counterclockwise from grid East",
        "class_codes": {name: code for code, name in CLASS_NAMES.items()} | {"outside": OUTSIDE},
        "valid_cells": result["valid_cells"], "headings": result["headings"],
        "best_fixed_heading_deg": result["headings"][best]["heading_deg"],
        "per_cell_best_heading": result["per_cell_best_heading"],
        "limits": "Static level-box screen on the prior DEM; not a swept-volume or navigation-error certificate.",
    }
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2))
    row = result["headings"][best]
    print(f"Best fixed heading {row['heading_deg']:.0f} deg: "
          f"{100 * row['nominal_of_valid']:.1f}% nominal, "
          f"{100 * row['liftable_of_valid']:.1f}% liftable, "
          f"{100 * row['unreachable_overhead_of_valid']:.1f}% unreachable overhead, "
          f"{100 * row['unknown_of_valid']:.1f}% unknown (of valid cells)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
