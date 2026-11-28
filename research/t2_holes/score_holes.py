"""Planned camera coverage of a prepared route: where does the plan leave holes?

The question is the one a survey planner has to answer before the dive: if the vehicle
flies this route as planned, which parts of the mapped seabed get no usable image?

The footprints come from the T2 mosaic study, unmodified (../scripts/mosaic_study/run.py
and pinhole.cpp): every exposure is traced onto 0.125 m patches of the prior map and a
patch counts as seen when it is in range, not hidden, sharp, and resolved finely enough.
Only the headline changes. The study's score, "share of the area in one connected
mosaic", depends on a link threshold that sits on the nominal overlap of a 2 m line
spacing (see results_20261127/README.md), so it is reported here for traceability only.

Two readings of the same route are given, because the study places the camera exactly
at the nominal standoff above the seabed everywhere, also where the vehicle box cannot
keep its margins there:

  as_planned         every exposure counts (optimistic);
  margins_respected  exposures are dropped where the box would have to rise above the
                     camera's range ceiling to keep the margins (first-order estimate:
                     the footprints of the remaining exposures are not recomputed).

Everything is read from this folder and from the planner one level up, by relative
path. Inputs are a flat folder as in ../data/case1_t2_uniform. The output directory
must not exist; summary.json is written last.

    python3 research/t2_holes/score_holes.py --out research/t2_holes/my_run
"""
import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import rasterio
from scipy import ndimage

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
PLANNER = RESEARCH.parent
sys.path.insert(0, str(RESEARCH / "scripts" / "mosaic_study"))
sys.path.insert(0, str(RESEARCH / "clearance_reference"))

import run as study  # noqa: E402  (the T2 evaluator, unmodified)
from src.clearance_free_space import (  # noqa: E402
    LIFTABLE, NOMINAL, OUTSIDE, UNKNOWN, UNREACHABLE, BoxEnvelope, Margins,
    classify, clearance_floor, required_lift)

SLOPE_BANDS_DEG = [(0, 15), (15, 30), (30, 45), (45, 90)]
MISSING_EVIDENCE = 1  # study reason code: the map has no supported surface there
REASONS = {2: "occluded", 3: "out_of_range", 4: "insufficient_detail", 5: "excess_blur"}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def feature_core(data, grid, subdivision):
    """The selected feature of the study (Case 1: the boulder), on the fine grid."""
    candidates = np.genfromtxt(data / "knoll_candidates.csv", names=True, delimiter=",",
                               dtype=None, encoding="utf8")
    selected = np.atleast_1d(candidates["id"][candidates["status"] == "selected"])
    if len(selected) != 1:
        return None
    cells = np.genfromtxt(data / "knoll_cells.csv", names=True, delimiter=",", dtype=None,
                          encoding="utf8")
    core = cells[(cells["id"] == selected[0]) & (cells["layer"] == "core")]
    mask = np.zeros_like(grid.target)
    mask[core["row"], core["col"]] = True
    return (grid.mask & mask.repeat(subdivision, 0).repeat(subdivision, 1)).ravel()


def coverage(views, target, mapped, core, slope, patch_m2, shape, reason=None):
    """Hole statistics for one view-count field. Percentages are of the target area."""
    hole, thin = mapped & (views == 0), mapped & (views < 2)
    pct = lambda part, whole: float(100 * part.sum() / whole.sum())  # noqa: E731
    out = dict(seen_once_or_more_pct=pct(target & (views >= 1), target),
               seen_twice_or_more_pct=pct(target & (views >= 2), target),
               hole_m2=float(hole.sum() * patch_m2), hole_pct=pct(hole, target),
               fewer_than_two_images_m2=float(thin.sum() * patch_m2),
               fewer_than_two_images_pct=pct(thin, target))
    if reason is not None:
        out["hole_m2_by_reason"] = {name: float((hole & (reason == code)).sum() * patch_m2)
                                    for code, name in REASONS.items()}
    labels, pieces = ndimage.label(hole.reshape(shape), structure=np.ones((3, 3)))
    sizes = np.bincount(labels.ravel())[1:] * patch_m2
    out["hole_pieces"] = dict(count=int(pieces), largest_m2=float(sizes.max(initial=0)),
                              larger_than_1_m2=int((sizes > 1).sum()))
    out["by_slope"] = []
    for low, high in SLOPE_BANDS_DEG:
        band = mapped & (slope >= low) & (slope < high)
        out["by_slope"].append(dict(slope_deg=[low, high], share_of_mapped_pct=pct(band, mapped),
                                    hole_pct_of_band=pct(band & (views == 0), band),
                                    fewer_than_two_images_pct_of_band=pct(band & (views < 2), band)))
    if core is not None:
        out["feature_core"] = dict(
            area_m2=float(core.sum() * patch_m2),
            no_image_pct=pct(core & (views == 0), core),
            fewer_than_two_images_pct=pct(core & (views < 2), core),
            share_of_all_holes_pct=float(100 * (core & hole).sum() / max(1, hole.sum())))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=RESEARCH / "data" / "case1_t2_uniform",
                        help="flat folder with the prepared route and map")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--envelope", type=Path, default=PLANNER / "config/shared/equipment/"
                        "geometry/rov_assembly_box.json")
    parser.add_argument("--margin-horizontal", type=float, default=1.0)
    parser.add_argument("--margin-vertical", type=float, default=0.5)
    parser.add_argument("--phase", type=float, default=0.0, help="trigger offset, fraction of "
                        "the frame interval")
    parser.add_argument("--subdivision", type=int, choices=[1, 2, 4, 8], default=4)
    parser.add_argument("--link-sweep", action="store_true",
                        help="also tabulate the study's one-mosaic score against its thresholds")
    args = parser.parse_args()
    if args.out.exists():
        parser.error(f"{args.out} already exists")
    data = args.data.resolve()

    payload = PLANNER / "config/shared/equipment/payloads/lass_rov.json"
    instrument = next(i for i in study.read(payload)["instruments"]
                      if i["id"] == "camera_left" and i["enabled"])
    files = dict(task=RESEARCH / "missions/t2_rov_lass.study.json",
                 mission=RESEARCH / "missions/case1_t1_rov_lass_exterior.json",
                 grid=data / "screen_grid.tif", stations=data / "stations.csv",
                 route=data / "global_route.json", clock=data / "clock.npz",
                 clearance=data / "clearance.npz", payload=payload,
                 camera=(payload.parent / instrument["sensor_file"]).resolve(),
                 envelope=args.envelope,
                 header=PLANNER / "acquisition/include/offline/acoustic.hpp",
                 native=PLANNER / "acquisition/src/ray_surface.cpp",
                 evaluator=Path(study.__file__).resolve(),
                 optics=Path(study.__file__).resolve().parent / "pinhole.cpp",
                 clearance_reference=RESEARCH / "clearance_reference/src/clearance_free_space.py")
    for extra in ("knoll_candidates.csv", "knoll_cells.csv"):
        if (data / extra).exists():
            files[extra] = data / extra
    missing = [str(p) for p in files.values() if not Path(p).exists()]
    if missing:
        parser.error("missing input: " + ", ".join(missing))

    # The same set-up as the study's main(), from this folder.
    task, mission = study.read(files["task"]), study.read(files["mission"])
    cfg = dict(task["geometric_screen"], spatial_cross_pass=True)
    model = next(m["parameters"] for m in study.read(files["camera"])["modes"]
                 if m["id"] == instrument["default_mode"])
    gsd_limit = task["product"]["minimum_feature_width_m"] / cfg["pixels_across_feature"]
    k = np.array([*model["intrinsics_fx_fy_cx_cy_px"]["value"], *model["image_size_px"]["value"],
                  *model["usable_range_m"]["value"], gsd_limit, cfg["maximum_motion_blur_px"]])
    grid = study.Terrain(files["grid"], args.subdivision)
    core = feature_core(data, grid, args.subdivision) if "knoll_cells.csv" in files else None
    stations = np.genfromtxt(files["stations"], names=True, delimiter=",", dtype=None,
                             encoding="utf8")
    with np.load(files["clock"]) as saved:
        schedule = dict(saved)
    if not np.allclose(schedule["xy"], np.column_stack((stations["east_m"], stations["north_m"])),
                       rtol=0, atol=1e-7):
        raise ValueError("clock and stations disagree")
    with np.load(files["clearance"]) as saved:
        states = saved["state"]
    heading = np.deg2rad(study.read(files["route"])["configuration"]
                         ["survey_heading_ccw_from_east_deg"])
    standoff = float(mission["survey"]["nominal_offset_m"])
    poses, leg, clear = study.optical_clock(schedule, stations, grid, mission, instrument, model,
                                            states, args.phase, heading)

    # evaluate() builds the footprint matrix (exposures x patches) and hands it to
    # build_mosaic(); keep a reference to it instead of copying the loop.
    kept = {}
    build_mosaic = study.build_mosaic

    def remember(footprints, *rest, **named):
        kept.setdefault("F", footprints)
        return build_mosaic(footprints, *rest, **named)

    study.build_mosaic = remember
    try:
        with tempfile.TemporaryDirectory() as tmp:
            lib = Path(tmp) / "optics.so"
            subprocess.run(["c++", "-std=c++17", "-O3", "-shared", "-fPIC",
                            "-I" + str(files["header"].parents[1]), str(files["optics"]),
                            str(files["native"]), "-o", str(lib)], check=True)
            rays = study.Rays(lib, grid)
            try:
                layers, metrics = study.evaluate(grid, poses, leg, clear, k, rays, cfg,
                                                 feature=core)
            finally:
                rays.lib.free_grid(rays.ptr)
    finally:
        study.build_mosaic = build_mosaic
    F = kept["F"].tocsr()
    finite = np.isfinite(poses).all(axis=(1, 2))

    shape = grid.mask.shape
    target = grid.mask.ravel()
    reason = layers["reason"].ravel()
    mapped = target & (reason != MISSING_EVIDENCE)
    views = np.asarray(F[np.flatnonzero(finite)].sum(axis=0)).ravel().astype(np.int32)
    if not np.array_equal(views[target], layers["usable_views"].ravel()[target]):
        raise RuntimeError("view counts disagree with the study's own layer")
    patch_m2 = grid.plan_area
    cell = grid.affine.a
    gy, gx = np.gradient(grid.z, cell)
    slope = np.degrees(np.arctan(np.hypot(gx, gy))).repeat(args.subdivision, 0).repeat(
        args.subdivision, 1).ravel()

    # Clearance of the vehicle box at each pose, heading along the survey lines.
    envelope = BoxEnvelope.from_equipment_json(files["envelope"])
    margins = Margins(args.margin_horizontal, args.margin_vertical)
    max_range = float(k[0] * gsd_limit)  # nadir range at which the detail limit is reached
    valid = np.isfinite(grid.z)
    floor, known = clearance_floor(grid.z, valid, cell, envelope, margins, heading, "bilinear")
    lift = required_lift(floor, grid.z, standoff)
    classes = classify(lift, known, valid, standoff, max_range)
    rows, cols = grid.z.shape

    def class_at(east, north):
        ok = np.isfinite(east) & np.isfinite(north)
        col = np.where(ok, (east - grid.affine.c) / cell, 0).astype(int).clip(0, cols - 1)
        row = np.where(ok, (grid.affine.f - north) / cell, 0).astype(int).clip(0, rows - 1)
        return np.where(ok, classes[row, col], OUTSIDE), np.where(ok, lift[row, col], np.nan)

    names = ((NOMINAL, "clear_at_standoff"), (LIFTABLE, "must_rise_camera_usable"),
             (UNREACHABLE, "must_rise_beyond_camera_range"), (UNKNOWN, "map_cannot_tell"),
             (OUTSIDE, "outside_map"))
    survey = stations[stations["kind"] == "survey"]
    on_route, lift_on_route = class_at(survey["east_m"], survey["north_m"])
    step = float(np.median(np.diff(survey["s_m"])))
    route_clearance = {name: float(100 * (on_route == code).mean()) for code, name in names}
    route_clearance.update(survey_length_m=float(len(survey) * step),
                           largest_rise_m=float(np.nanmax(lift_on_route)))
    at_pose, _ = class_at(poses[:, 0, 0], poses[:, 0, 1])
    respect = finite & (at_pose != UNREACHABLE)
    strict = respect & (at_pose != LIFTABLE)
    views_respect = np.asarray(F[np.flatnonzero(respect)].sum(axis=0)).ravel()
    views_strict = np.asarray(F[np.flatnonzero(strict)].sum(axis=0)).ravel()

    summary = dict(
        question="Which parts of the mapped seabed get no usable image if the route is flown "
                 "as planned?",
        settings=dict(standoff_m=standoff, camera_range_ceiling_m=max_range,
                      pixels_across_feature=cfg["pixels_across_feature"],
                      feature_width_m=task["product"]["minimum_feature_width_m"],
                      margin_horizontal_m=margins.horizontal, margin_vertical_m=margins.vertical,
                      survey_heading_ccw_from_east_deg=float(np.degrees(heading)),
                      trigger_phase=args.phase, patch_m=float(cell / args.subdivision),
                      status="camera and box values are provisional study values"),
        area=dict(target_m2=float(target.sum() * patch_m2), mapped_m2=float(mapped.sum() * patch_m2),
                  not_mapped_m2=float((target & ~mapped).sum() * patch_m2)),
        exposures=dict(total=int(len(poses)), with_pose=int(finite.sum()),
                       dropped_beyond_camera_range=int((finite & ~respect).sum()),
                       dropped_any_rise=int((finite & ~strict).sum())),
        route_clearance_pct_of_survey_length=route_clearance,
        as_planned=coverage(views, target, mapped, core, slope, patch_m2, shape, reason),
        margins_respected=coverage(views_respect, target, mapped, core, slope, patch_m2, shape),
        margins_respected_no_rise_at_all=coverage(views_strict, target, mapped, core, slope,
                                                  patch_m2, shape),
        study_score_for_traceability=dict(
            warning="threshold artefact, do not use as a planning criterion",
            one_mosaic_fraction=metrics["best_plan_fraction"],
            pooled_two_view_fraction=metrics["pooled_plan_fraction"],
            components=metrics["components"], along_links=metrics["along_links"],
            cross_links=metrics["cross_links"]))
    if args.link_sweep:
        area = np.nan_to_num(grid.area.ravel())
        sweep = []
        for along in (0.5, 0.8):
            for across in (0.2, 0.3, 0.4, 0.5, 0.55, 0.58, 0.6, 0.62, 0.65):
                rule = dict(cfg, minimum_along_strip_overlap=along,
                            minimum_across_strip_overlap=across)
                _, best, graph = build_mosaic(F, leg, finite, area, rule)
                sweep.append(dict(along_min=along, across_min=across,
                                  one_mosaic_fraction=float(best.sum() / target.sum()),
                                  cross_links=graph["cross_links"]))
        summary["study_score_for_traceability"]["against_link_thresholds"] = sweep
    summary["inputs"] = {name: dict(path=str(Path(p).resolve().relative_to(PLANNER))
                                    if PLANNER in Path(p).resolve().parents else str(p),
                                    sha256=sha256(p)) for name, p in files.items()}

    args.out.mkdir(parents=True)
    hole_class = np.zeros(target.size, dtype="int16")  # 0 two or more, 1 one, 2 hole, 3 not mapped
    hole_class[views == 1] = 1
    hole_class[views == 0] = 2
    hole_class[target & ~mapped] = 3
    layers_out = {"usable_images_as_planned": views, "usable_images_margins_respected": views_respect,
                  "hole_class_as_planned": hole_class,
                  "feature_core": np.zeros_like(views) if core is None else core.astype("int16")}
    with rasterio.open(args.out / "holes.tif", "w", driver="GTiff", height=shape[0], width=shape[1],
                       count=len(layers_out), dtype="int16", nodata=-1, crs=grid.crs,
                       transform=grid.fine, compress="deflate") as ds:
        for band, (name, values) in enumerate(layers_out.items(), 1):
            raster = np.asarray(values, dtype="int16").reshape(shape).copy()
            raster[~grid.mask] = -1
            ds.write(raster, band)
            ds.set_band_description(band, name)
    with rasterio.open(args.out / "clearance_classes_route_heading.tif", "w", driver="GTiff",
                       height=rows, width=cols, count=1, dtype="int16", nodata=-1, crs=grid.crs,
                       transform=grid.affine, compress="deflate") as ds:
        ds.write(classes.astype("int16"), 1)
        ds.set_band_description(1, "0 nominal, 1 liftable, 2 unreachable, 3 unknown, -1 outside "
                                   "(Python reference codes)")
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    short = {key: summary[key] for key in ("area", "route_clearance_pct_of_survey_length")}
    for key in ("as_planned", "margins_respected"):
        short[key] = {name: value for name, value in summary[key].items()
                      if name in ("hole_m2", "hole_pct", "seen_twice_or_more_pct", "feature_core")}
    print(json.dumps(short, indent=2))


if __name__ == "__main__":
    main()
