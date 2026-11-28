"""Checks of the multibeam (T1) screen before its numbers are used.

Four questions, one run:

  reproduce   does the tool give the archived pass/fail/unknown counts for the uniform
              route on the simplified Case 1 map?
  planes      do its footprint axes, sample spacings, incidence and range agree with an
              independent model on four planes? The independent model uses ray-plane
              intersection and finite differences only, none of the tool's formulas.
  speed       how does the passing share move with vehicle speed? Along-track spacing is
              speed / ping rate, so the screen has a cliff where that reaches its limit.
  stations    is the result converged in the numerical station spacing? Stations finer
              than the archived 0.125 m are interpolated from it.

The tool is the planner's own `t1_multibeam_screen`; nothing here re-implements it.
Inputs are read from ../data/case1_t1_uniform by relative path. The output directory
must not exist; summary.json is written last.

    python3 research/t1_screen_check/check_t1_screen.py --out research/t1_screen_check/my_run
"""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
PLANNER = RESEARCH.parent
RAD = np.pi / 180
COLUMNS = ["score", "major_m", "minor_m", "along_m", "across_m", "incidence_deg", "range_m"]
STATION_HEADER = ("s_m,east_m,north_m,z_m,heading_rad,pitch_rad,dx_ds,dy_ds,dz_ds,dh_ds,db_ds,"
                  "eligible,kind")
# Archived counts, case1_simplified_t1_global/baseline_and_sensitivity.csv
ARCHIVED = {0.5: (33181, 1240, 130), 0.25: (33588, 879, 84), 0.125: (33768, 727, 56)}


def screen(tool, grid, model, stations, work, tag):
    """Run the tool once and return its per-bin table."""
    model_file, out = work / f"model_{tag}.json", work / f"cells_{tag}.csv"
    model_file.write_text(json.dumps(model, indent=1))
    subprocess.run([str(tool), "--grid", str(grid), "--model", str(model_file), "--stations",
                    str(stations), "--output", str(out)], check=True)
    cells = pd.read_csv(out)
    out.unlink()
    return cells


def counts(cells):
    passing = int((cells.score <= 1).sum())
    failing = int(((cells.score > 1) & np.isfinite(cells.score)).sum())
    return dict(bins=len(cells), passing=passing, failing=failing,
                unknown=len(cells) - passing - failing, pass_pct=float(100 * passing / len(cells)))


def ray(yaw, pitch, theta):
    """Beam direction: fan across track, boresight pitched forward (the tool's convention)."""
    forward = np.array([np.cos(yaw), np.sin(yaw), 0.0])
    right = np.array([forward[1], -forward[0], 0.0])
    bore = forward * np.sin(pitch) + np.array([0, 0, -1.0]) * np.cos(pitch)
    return right * np.sin(theta) + bore * np.cos(theta)


def plane_case(tool, model, work, name, gx, gy, yaw, pitch, dz, dyaw, dpitch, height):
    """One sensor pose over the plane z = -100 + gx x + gy y; best observation per bin."""
    rows = cols = 81
    cell, west, north = 0.5, 1000.0, 2000.0
    xs = west + (np.arange(cols) + .5) * cell
    ys = north - (np.arange(rows) + .5) * cell
    x0, y0 = xs[cols // 2] + 0.13, ys[rows // 2] - 0.21

    def surface(x, y):
        return -100 + gx * (x - x0) + gy * (y - y0)

    X, Y = np.meshgrid(xs, ys)
    z = surface(X, Y)
    normal = np.array([-gx, -gy, 1.0])
    normal /= np.linalg.norm(normal)
    support = np.ones((rows, cols))
    support[-1, :] = support[:, -1] = 0
    grid = work / f"plane_{name}.tif"
    with rasterio.open(grid, "w", driver="GTiff", height=rows, width=cols, count=3,
                       dtype="float64", crs="EPSG:32610",
                       transform=from_origin(west, north, cell, cell)) as ds:
        for band, (values, label) in enumerate(((z, "elevation_m"), (np.ones_like(z), "target_bin"),
                                                (support, "supported_interpolation_rectangle")), 1):
            ds.write(values, band)
            ds.set_band_description(band, label)
    origin = np.array([x0, y0, surface(x0, y0) + height])
    dp = np.array([np.cos(yaw), np.sin(yaw), dz])
    stations = work / f"plane_{name}_station.csv"
    stations.write_text(STATION_HEADER + "\n" + ",".join(
        repr(float(v)) for v in (0.0, *origin, yaw, pitch, *dp, dyaw, dpitch)) + ",1,survey\n")
    tool_cells = screen(tool, grid, model, stations, work, f"plane_{name}")

    beams = model["beams"]
    low, high = model["sector_deg"]
    delta = (high - low) * RAD / (beams - 1)
    thetas = low * RAD + np.arange(beams) * delta
    foot = np.array([x0, y0, surface(x0, y0)])

    def hit(start, direction):
        t = (normal @ (foot - start)) / (normal @ direction)
        return t, start + t * direction

    eps = 1e-6
    ranges, points = zip(*(hit(origin, ray(yaw, pitch, th)) for th in thetas))
    ranges, points = np.array(ranges), np.array(points)
    valid = (ranges > 0) & (ranges <= model["range_m"][1])
    best = {}
    for i, th in enumerate(thetas):
        left, right = (i - 1 if i else 1), (i + 1 if i + 1 < beams else i - 1)
        if not (valid[i] and valid[left] and valid[right]):
            continue
        d, q, rng = ray(yaw, pitch, th), points[i], ranges[i]
        e_along = (ray(yaw, pitch + eps, th) - ray(yaw, pitch - eps, th)) / (2 * eps)
        e_along /= np.linalg.norm(e_along)
        e_across = (ray(yaw, pitch, th + eps) - ray(yaw, pitch, th - eps)) / (2 * eps)

        def jacobian(e):
            a, b = d + eps * e, d - eps * e
            return (hit(origin, a / np.linalg.norm(a))[1]
                    - hit(origin, b / np.linalg.norm(b))[1]) / (2 * eps)

        j_along, j_across = jacobian(e_along), jacobian(e_across)
        axes = np.linalg.svd(np.column_stack((j_along * model["beamwidth_deg"][0] * RAD,
                                              j_across * model["beamwidth_deg"][1] * RAD)),
                             compute_uv=False)
        ahead = hit(origin + dp * eps, ray(yaw + dyaw * eps, pitch + dpitch * eps, th))[1]
        behind = hit(origin - dp * eps, ray(yaw - dyaw * eps, pitch - dpitch * eps, th))[1]
        along = (np.linalg.norm(ahead - behind) / (2 * eps) * model["speed_mps"]
                 / (np.linalg.norm(dp) * model["ping_hz"]))
        across = max(np.linalg.norm(j_across) * delta, np.linalg.norm(points[left] - q),
                     np.linalg.norm(points[right] - q))
        score = max(axes[0] / model["footprint_limits_m"][0], axes[1] / model["footprint_limits_m"][1],
                    along / model["sampling_limits_m"][0], across / model["sampling_limits_m"][1],
                    model["range_m"][0] / rng, rng / model["range_m"][1])
        col, row = int((q[0] - west) / cell), int((north - q[1]) / cell)
        if 0 <= row < rows and 0 <= col < cols:
            record = (score, axes[0], axes[1], along, across,
                      np.degrees(np.arccos(np.clip(-d @ normal, -1, 1))), rng)
            if (row, col) not in best or score < best[(row, col)][0]:
                best[(row, col)] = record
    scored = tool_cells[np.isfinite(tool_cells.score)]
    keys = set(zip(scored.row, scored.col))
    worst = np.zeros(len(COLUMNS))
    for _, cell_row in scored.iterrows():
        key = (int(cell_row.row), int(cell_row.col))
        if key in best:
            worst = np.maximum(worst, np.abs(np.array(best[key])
                                             - cell_row[COLUMNS].values.astype(float)))
    return dict(case=name, slope_east=gx, slope_north=gy, yaw_rad=yaw, pitch_rad=pitch,
                scored_bins_tool=len(keys), scored_bins_independent=len(best),
                same_bins=bool(keys == set(best)),
                passing_tool=int((scored.score <= 1).sum()),
                passing_independent=int(sum(v[0] <= 1 for v in best.values())),
                largest_difference=dict(zip(COLUMNS, worst.tolist())))


def densify(stations, step):
    """Poses every `step` metres, linear between archived stations; gaps stay gaps."""
    s = stations.s_m.values
    new_s = np.arange(0, s[-1] + 1e-9, step)
    i = np.clip(np.searchsorted(s, new_s, side="right") - 1, 0, len(s) - 2)
    w = (new_s - s[i]) / (s[i + 1] - s[i])
    out = {"s_m": new_s}
    numeric = ["east_m", "north_m", "z_m", "heading_rad", "pitch_rad", "dx_ds", "dy_ds", "dz_ds",
               "dh_ds", "db_ds"]
    for name in numeric:
        v = stations[name].values.astype(float)
        if name == "heading_rad":
            v = np.unwrap(v)
        out[name] = v[i] + w * (v[i + 1] - v[i])
    out["eligible"] = (stations.eligible.values[i] & stations.eligible.values[i + 1]).astype(int)
    out["kind"] = np.where(stations.kind.values[i] == stations.kind.values[i + 1],
                           stations.kind.values[i], "transfer")
    dense = pd.DataFrame(out)
    needed = [n for n in numeric if n != "dz_ds"]
    dense.loc[dense.eligible.eq(1) & ~np.isfinite(dense[needed]).all(axis=1), "eligible"] = 0
    return dense


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--tool", type=Path,
                        default=PLANNER / "build/acquisition/t1_multibeam_screen")
    parser.add_argument("--data", type=Path, default=RESEARCH / "data/case1_t1_uniform")
    args = parser.parse_args()
    if args.out.exists():
        parser.error(f"{args.out} already exists")
    if not args.tool.exists():
        parser.error(f"{args.tool} not found: build the planner or pass --tool")
    grid, model_file = args.data / "screen_grid.tif", args.data / "acoustic_model.json"
    model = json.loads(model_file.read_text())
    args.out.mkdir(parents=True)
    work = args.out / "work"
    work.mkdir()

    reproduce = []
    for step, expected in ARCHIVED.items():
        got = counts(screen(args.tool, grid, model, args.data / f"stations_{step}.csv", work,
                            f"step_{step}"))
        got.update(station_step_m=step, archived=dict(zip(("passing", "failing", "unknown"),
                                                          expected)),
                   same_counts=bool((got["passing"], got["failing"], got["unknown"]) == expected))
        reproduce.append(got)

    planes = [plane_case(args.tool, model, work, *case) for case in (
        ("flat_level", 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0),
        ("flat_yawed_pitched", 0.0, 0.0, 0.7, 0.2, 0.0, 0.0, 0.0, 3.0),
        ("cross_slope_with_rates", 0.3, 0.2, 0.3, 0.1, 0.1, 0.05, -0.03, 3.0),
        ("steep_face", 0.9, -0.4, 1.1, -0.15, 0.3, -0.08, 0.04, 2.5))]

    finest = args.data / "stations_0.125.csv"
    speed = []
    for v in (0.10, 0.15, 0.18, 0.20, 0.22, 0.24, 0.245, 0.25, 0.255, 0.26, 0.30):
        row = counts(screen(args.tool, grid, dict(model, speed_mps=v), finest, work, f"speed_{v}"))
        row.update(speed_mps=v, flat_seabed_ping_spacing_over_limit=v / model["ping_hz"]
                   / model["sampling_limits_m"][0])
        speed.append(row)

    archived = pd.read_csv(finest)
    density = []
    for step in (0.0625, 0.04, 0.02):
        dense = work / f"stations_{step}.csv"
        densify(archived, step).to_csv(dense, index=False, float_format="%.17g", na_rep="nan")
        row = counts(screen(args.tool, grid, model, dense, work, f"dense_{step}"))
        row.update(station_step_m=step, stations="interpolated from the archived 0.125 m poses")
        density.append(row)
        dense.unlink()

    summary = dict(
        tool=str(args.tool), model=model,
        reproduce=reproduce, planes=planes, speed=speed,
        stations=[dict(r, stations="archived") for r in reproduce] + density,
        inputs={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                for p in sorted(args.data.iterdir()) if p.is_file()})
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("reproduce:", [(r["station_step_m"], r["same_counts"]) for r in reproduce])
    print("planes:", [(p["case"], p["same_bins"], max(p["largest_difference"].values()))
                      for p in planes])
    print("speed:", [(r["speed_mps"], round(r["pass_pct"], 1)) for r in speed])
    print("stations:", [(r["station_step_m"], round(r["pass_pct"], 2)) for r in summary["stations"]])


if __name__ == "__main__":
    main()
