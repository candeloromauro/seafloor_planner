"""Sweep clearance margins and vehicle boxes over prepared DEMs; write one CSV.

Example, from the offline_cpp root:

    ./bin/python scripts/clearance_margin_sweep.py \\
        --dem Case1=output/simplified_bathymetry/Case1/original_common_grid.tif \\
        --dem Case2=output/simplified_bathymetry/Case2/original_common_grid.tif \\
        --envelope rov=config/equipment/geometry/rov_assembly_box.json \\
        --envelope lasauv=config/equipment/geometry/lasauv_assembly_box.json \\
        --margins 1.0,1.0 --margins 1.0,0.5 --margins 0.5,0.5 \\
        --standoff 3.0 --max-range 3.67 --output output/clearance_margin_sweep.csv

Each row is one DEM, envelope, margin pair and product ceiling at the best
single heading, plus the per-cell best heading. Fractions are of valid cells.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.clearance_free_space import (  # noqa: E402
    BoxEnvelope, Margins, _read_dem, critical_slope, feasibility_over_headings,
)


def named(value: str) -> tuple[str, Path]:
    name, _, path = value.partition("=")
    if not name or not path:
        raise argparse.ArgumentTypeError("use NAME=PATH")
    return name, Path(path)


def pair(value: str) -> Margins:
    horizontal, _, vertical = value.partition(",")
    return Margins(float(horizontal), float(vertical))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--dem", type=named, action="append", required=True)
    parser.add_argument("--envelope", type=named, action="append", required=True)
    parser.add_argument("--margins", type=pair, action="append", required=True,
                        help="HORIZONTAL,VERTICAL in metres; repeatable")
    parser.add_argument("--standoff", type=float, required=True)
    parser.add_argument("--max-range", type=float, action="append", required=True)
    parser.add_argument("--heading-step", type=float, default=15.0)
    parser.add_argument("--support", choices=("bilinear", "nodal"), default="bilinear")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.output.exists():
        parser.error(f"{args.output} already exists")

    headings = np.radians(np.arange(0.0, 180.0, args.heading_step))
    rows = []
    for dem_name, dem_path in args.dem:
        z, valid, cell, _ = _read_dem(dem_path)
        for env_name, env_path in args.envelope:
            envelope = BoxEnvelope.from_equipment_json(env_path)
            for margins in args.margins:
                for max_range in args.max_range:
                    result = feasibility_over_headings(
                        z, valid, cell, envelope, margins, args.standoff, max_range,
                        headings, args.support)
                    best = result["headings"][result["best_fixed_heading_index"]]
                    centred = not (envelope.forward or envelope.starboard)
                    rows.append({
                        "dem": dem_name, "envelope": env_name,
                        "margin_horizontal_m": margins.horizontal,
                        "margin_vertical_m": margins.vertical,
                        "standoff_m": args.standoff, "max_range_m": max_range,
                        "support": args.support,
                        "critical_slope_upslope_deg": round(float(np.degrees(critical_slope(
                            envelope, margins, args.standoff, 0.0))), 2) if centred else "",
                        "critical_slope_contour_deg": round(float(np.degrees(critical_slope(
                            envelope, margins, args.standoff, np.pi / 2))), 2) if centred else "",
                        "best_heading_deg": best["heading_deg"],
                        "nominal": round(best["nominal_of_valid"], 4),
                        "liftable": round(best["liftable_of_valid"], 4),
                        "unreachable_overhead": round(best["unreachable_overhead_of_valid"], 4),
                        "unknown": round(best["unknown_of_valid"], 4),
                        "nominal_of_known": round(best["nominal_of_known"], 4),
                        "max_lift_m": round(best["max_lift_m"], 3),
                        "per_cell_nominal": round(result["per_cell_best_heading"]["nominal_of_valid"], 4),
                        "per_cell_unreachable": round(
                            result["per_cell_best_heading"]["unreachable_overhead_of_valid"], 4),
                    })
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
