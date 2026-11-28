"""Run route_height on the Case 1 standard route and check it against reference.py.

    python3 research/route_height/check_route_height.py --out research/route_height/my_run

For each grade limit it runs the C++ tool, recomputes every column of its station
table with the Python reference, and records the largest difference. It also
collects the numbers of the grade sweep. The output folder must be new; summary.json
is written last.
"""
import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
PLANNER = RESEARCH.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(RESEARCH / "scripts" / "mosaic_study"))
import reference as ref  # noqa: E402
import run as study  # noqa: E402

# Printed with six decimals by the tool; elevations are float32 in both.
METRE_TOLERANCE = 2e-6


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def largest(a, b):
    both = np.isfinite(a) & np.isfinite(b)
    return float(np.abs(a[both] - b[both]).max()) if both.any() else 0.0


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True, help="new output folder")
    parser.add_argument("--data", type=Path, default=RESEARCH / "data" / "case1_t2_uniform")
    parser.add_argument("--tool", type=Path, default=PLANNER / "build_height" / "route_height")
    parser.add_argument("--envelope", type=Path, default=PLANNER / "config/shared/equipment/"
                        "geometry/rov_assembly_box.json")
    parser.add_argument("--grades", type=float, nargs="+", default=[0.25, 0.5, 1.0, 2.0, 4.0])
    parser.add_argument("--margin-horizontal", type=float, default=1.0)
    parser.add_argument("--margin-vertical", type=float, default=0.5)
    parser.add_argument("--standoff", type=float, default=3.0)
    parser.add_argument("--max-range", type=float, default=3.6710719530102796,
                        help="camera range at which 1 cm still covers 3 pixels")
    parser.add_argument("--speed", type=float, default=0.2)
    parser.add_argument("--acceleration", type=float, default=0.05)
    parser.add_argument("--max-vertical-speed", type=float, default=0.2)
    parser.add_argument("--yaw-rate", type=float, default=10.0, help="deg/s")
    parser.add_argument("--yaw-acceleration", type=float, default=5.0, help="deg/s2")
    parser.add_argument("--pitch-rate", type=float, default=2.0, help="deg/s")
    parser.add_argument("--pitch-acceleration", type=float, default=1.0, help="deg/s2")
    args = parser.parse_args()
    if args.out.exists():
        sys.exit(f"Output folder already exists: {args.out}")
    if not args.tool.exists():
        sys.exit(f"Tool not found: {args.tool} (build it, or pass --tool)")
    files = dict(dem=args.data / "dem.tif", stations=args.data / "stations.csv",
                 map_with_masks=args.data / "screen_grid.tif", envelope=args.envelope,
                 archived_preparation=args.data / "preparation.json",
                 reference=HERE / "reference.py")
    args.out.mkdir(parents=True)
    started = time.time()

    stations = pd.read_csv(files["stations"])
    s, east, north = (stations[name].to_numpy() for name in ("s_m", "east_m", "north_m"))
    heading, pitch = stations["heading_rad"].to_numpy(), stations["pitch_rad"].to_numpy()
    with rasterio.open(files["dem"]) as source:
        z = source.read(1).astype(float)
        west, north_edge, cell = source.transform.c, source.transform.f, source.transform.a
    terrain = study.Terrain(files["map_with_masks"], 1)
    if not np.array_equal(terrain.z, z, equal_nan=True):
        sys.exit("dem.tif is not band 1 of screen_grid.tif")
    envelope = json.loads(files["envelope"].read_text())
    size, centre = envelope["size_xyz_m"]["value"], envelope["center_m"]["value"]
    box = dict(length=size[0], width=size[1], forward=centre[0], starboard=centre[1],
               bottom=centre[2] + size[2] / 2)  # z is down: lowest face below the sensor
    motion = dict(speed=args.speed, acceleration=args.acceleration,
                  max_vertical=args.max_vertical_speed,
                  yaw_rate=np.radians(args.yaw_rate), yaw_acceleration=np.radians(args.yaw_acceleration),
                  pitch_rate=np.radians(args.pitch_rate),
                  pitch_acceleration=np.radians(args.pitch_acceleration))
    headroom = args.max_range - args.standoff

    # Everything that does not depend on the grade limit, by the reference.
    seabed, nominal = ref.nominal_height(terrain, east, north, heading, pitch, args.standoff)
    allowance = ref.motion_allowance(east, north, heading, ref.box_reach(box, args.margin_horizontal))
    highest = ref.highest_under_box(z, west, north_edge, cell, box, args.margin_horizontal,
                                    east, north, heading, allowance)
    floor = highest + box["bottom"] + args.margin_vertical
    lower = np.fmax(nominal, floor)
    weight = np.zeros(len(s))
    weight[:-1] += np.diff(s) / 2
    weight[1:] += np.diff(s) / 2
    survey = (stations["kind"] == "survey").to_numpy()

    runs, worst = [], {}
    for grade in args.grades:
        folder = args.out / f"grade_{grade:g}"
        command = [str(args.tool), "--dem", str(files["dem"]), "--stations", str(files["stations"]),
                   "--envelope", str(files["envelope"]),
                   "--margin-horizontal", repr(args.margin_horizontal),
                   "--margin-vertical", repr(args.margin_vertical),
                   "--standoff", repr(args.standoff), "--max-range", repr(args.max_range),
                   "--max-grade", repr(grade), "--speed", repr(args.speed),
                   "--acceleration", repr(args.acceleration),
                   "--max-vertical-speed", repr(args.max_vertical_speed),
                   "--yaw-rate", repr(args.yaw_rate), "--yaw-acceleration", repr(args.yaw_acceleration),
                   "--pitch-rate", repr(args.pitch_rate),
                   "--pitch-acceleration", repr(args.pitch_acceleration), "--output", str(folder)]
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
        table = pd.read_csv(folder / "stations_height.csv", keep_default_na=False,
                            na_values=["nan", "-nan"])
        tool = json.loads((folder / "summary.json").read_text())

        height = ref.bridge_unbounded(s, lower, ref.lowest_profile(s, lower, grade))
        state, binding = ref.classify(nominal, floor, lower, height, headroom)
        clock, moving_s, waiting_s = ref.time_route(s, heading, pitch, height, motion)

        columns = dict(seabed_m=seabed, nominal_m=nominal, allowance_m=allowance,
                       highest_m=highest, floor_m=floor, height_m=height)
        difference = {name: largest(table[name].to_numpy(), value) for name, value in columns.items()}
        pattern = {name: int((np.isfinite(table[name].to_numpy()) != np.isfinite(value)).sum())
                   for name, value in columns.items()}
        # States and bindings turn on exact equalities; the table has six decimals,
        # so compare the labels and count the stations that differ.
        labels = dict(state=int((table["state"].to_numpy() != state).sum()),
                      binding=int((table["binding"].to_numpy() != binding).sum()))
        time_difference = float(np.abs(table["time_s"].to_numpy() - clock).max())
        check = dict(largest_difference_m=difference, finite_pattern_mismatches=pattern,
                     label_mismatches=labels,
                     time=dict(tool_total_s=float(table["time_s"].iloc[-1]),
                               reference_total_s=float(clock[-1]),
                               largest_arrival_difference_s=time_difference,
                               reference_moving_s=moving_s, reference_stationary_s=waiting_s))
        for name, value in difference.items():
            worst[name] = max(worst.get(name, 0.0), value)
        worst["pattern"] = max(worst.get("pattern", 0), max(pattern.values()))
        worst["labels"] = max(worst.get("labels", 0), max(labels.values()))
        worst["time_relative"] = max(worst.get("time_relative", 0.0),
                                     time_difference / float(clock[-1]))

        lines = tool["by_kind"]["survey"]
        lift = height - nominal
        runs.append(dict(
            max_grade=grade, check=check,
            survey_lines=dict(
                length_m=lines["length_m"],
                nominal_m=lines["nominal_m"], lifted_within_range_m=lines["lifted_m"],
                beyond_range_m=lines["beyond_range_m"], unknown_m=lines["unknown_m"],
                no_pose_m=lines["no_pose_m"],
                largest_lift_m=lines["largest_lift_m"], mean_lift_m=lines["mean_lift_m"],
                reference_beyond_range_m=float(weight[survey & (state == "beyond_range")].sum()),
                reference_lifted_m=float(weight[survey & (state == "lifted")].sum()),
                reference_largest_lift_m=float(np.nanmax(lift[survey]))),
            time_s=dict(planned_height=tool["time_planned_height"]["total_s"],
                        nominal_height=tool["time_nominal_height"]["total_s"],
                        level=tool["time_level"]["total_s"]),
            tool_summary=str((folder / "summary.json").relative_to(args.out))))
        print(f"grade {grade:g}: lifted {lines['lifted_m']:.1f} m, beyond range "
              f"{lines['beyond_range_m']:.1f} m of {lines['length_m']:.0f} m of survey line; "
              f"time {tool['time_planned_height']['total_s']:.0f} s; "
              f"largest difference {max(difference.values()):.1e} m, "
              f"{max(labels.values())} label and {max(pattern.values())} pattern mismatches, "
              f"arrival times within {time_difference:.2f} s")

    # The route flown as planned, at its nominal height (does not depend on the grade).
    known = np.isfinite(nominal) & np.isfinite(floor)
    breach = known & (floor > nominal)
    reached = known & (highest >= nominal - box["bottom"])
    as_planned = dict(
        margin_breach_m=float(weight[survey & breach].sum()),
        deepest_breach_m=float((floor - nominal)[survey & breach].max()),
        seabed_reaches_box_bottom_m=float(weight[survey & reached].sum()),
        tool=tool["by_kind"]["survey"]["at_nominal_height"])
    archived = json.loads(files["archived_preparation"].read_text())
    passed = bool(all(worst[name] <= METRE_TOLERANCE for name in
                      ("seabed_m", "nominal_m", "allowance_m", "highest_m", "floor_m", "height_m"))
                  and worst["pattern"] == 0 and worst["labels"] == 0
                  and worst["time_relative"] <= 2e-3)
    summary = dict(
        question="Does the C++ height component agree with an independent Python reference on "
                 "the Case 1 standard route, and what does the grade limit trade?",
        settings=dict(standoff_m=args.standoff, max_range_m=args.max_range,
                      margin_horizontal_m=args.margin_horizontal,
                      margin_vertical_m=args.margin_vertical, speed_mps=args.speed,
                      acceleration_mps2=args.acceleration,
                      max_vertical_mps=args.max_vertical_speed, yaw_rate_deg_s=args.yaw_rate,
                      yaw_acceleration_deg_s2=args.yaw_acceleration,
                      pitch_rate_deg_s=args.pitch_rate,
                      pitch_acceleration_deg_s2=args.pitch_acceleration,
                      status="box, camera and vehicle limits are provisional study values"),
        stations=int(len(s)), route_length_m=float(s[-1] - s[0]),
        survey_line_length_m=float(weight[survey].sum()),
        agreement=dict(passed=passed, metre_tolerance=METRE_TOLERANCE,
                       time_relative_tolerance=2e-3, worst=worst),
        survey_lines_at_nominal_height=as_planned,
        archived_clock_s=dict(total=archived["total_s"],
                              note="clock stored with the route by the earlier Python studies"),
        grade_sweep=runs,
        inputs={name: dict(path=str(path), sha256=sha256(path)) for name, path in files.items()},
        seconds=round(time.time() - started, 1))
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1))
    print("agreement:", "PASSED" if passed else "FAILED", json.dumps(worst))
    print("written:", args.out / "summary.json")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
