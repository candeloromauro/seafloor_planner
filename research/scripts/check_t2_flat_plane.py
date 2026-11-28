"""Analytical reference for T2; no DEM, renderer, or field calibration required."""

import argparse
import json
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Image:
    x: float  # Across-track camera center on the flat plane (m).
    y: float  # Along-track center (m).
    strip: int
    frame: int


def connected_images(images, width, length, along_min, across_min):
    """Components of usable images on two parallel strips with aligned triggers."""
    neighbors = [[] for _ in images]
    for j, a in enumerate(images):
        for k, b in enumerate(images[:j]):
            same_strip = a.strip == b.strip
            if same_strip and abs(a.frame - b.frame) != 1:
                continue
            # Equal rectangles: intersection area divided by either footprint area.
            overlap = max(0, 1 - abs(a.x - b.x) / width) * max(0, 1 - abs(a.y - b.y) / length)
            if overlap >= (along_min if same_strip else across_min):
                neighbors[j].append(k)
                neighbors[k].append(j)
    remaining = set(range(len(images)))
    groups = []
    while remaining:
        stack = [remaining.pop()]
        group = []
        while stack:
            j = stack.pop()
            group.append(images[j])
            for k in neighbors[j]:
                if k in remaining:
                    remaining.remove(k)
                    stack.append(k)
        groups.append(group)
    return groups


def supported_area(images, width, length, min_views):
    """Exact area covered at least min_views times in a fixed 12 x 4 m AOI."""
    # Footprint edges partition the target into rectangles of constant view count.
    xs, ys = {-6.0, 6.0}, {-2.0, 2.0}
    for image in images:
        xs.update(x for x in (image.x - width/2, image.x + width/2) if -6 < x < 6)
        ys.update(y for y in (image.y - length/2, image.y + length/2) if -2 < y < 2)
    xs, ys = sorted(xs), sorted(ys)
    area = 0.0
    for left, right in zip(xs, xs[1:]):
        for low, high in zip(ys, ys[1:]):
            x, y = (left + right)/2, (low + high)/2
            views = sum(abs(x-im.x) < width/2 and abs(y-im.y) < length/2 for im in images)
            if views >= min_views:
                area += (right-left)*(high-low)
    return area


def run(study, camera):
    fixture, screen = study["flat_plane_fixture"], study["geometric_screen"]
    if camera["id"] != fixture["sensor_id"]:
        raise ValueError("Camera profile does not match the fixture.")
    p = next(m["parameters"] for m in camera["modes"] if m["id"] == fixture["mode_id"])
    z = fixture["standoff_m"]
    nx, ny = p["image_size_px"]["value"]
    fx, fy, _, _ = p["intrinsics_fx_fy_cx_cy_px"]["value"]
    cadence = p["frame_rate_hz"]["value"]
    width, length = z*nx/fx, z*ny/fy
    gsd = max(z/fx, z/fy)
    detail = study["product"]["minimum_feature_width_m"]
    print(f"Requested feature: {100*detail:g} cm; worst flat-plane GSD: {1000*gsd:.3f} mm/px")
    for pixels in [screen["pixels_across_feature"], *screen["pixels_across_feature_sensitivity"]]:
        print(f"{pixels} px/feature: limit {1000*detail/pixels:.3f} mm/px; "
              f"sampling gate {'passes' if gsd <= detail/pixels else 'fails'}")

    range_min, range_max = p["usable_range_m"]["value"]
    # Use a sufficient whole-image range gate: even the farthest corner must qualify.
    # Fixtures outside this envelope need partial footprints, not this rectangle oracle.
    if not range_min <= z or (z*z + (width/2)**2 + (length/2)**2)**0.5 > range_max:
        raise ValueError("Full rectangular footprints are outside the fixture range envelope.")
    for v in fixture["compare_speeds_mps"]:
        step = v/cadence
        blur = v*max(p["exposure_s"]["value"])/(z/fy)
        print(f"{v:.2f} m/s: frame step {step:.3f} m; along overlap {100*(1-step/length):.1f}%; "
              f"worst-exposure translational blur {blur:.2f} px")
        for separation in fixture["strip_separations_m"]:
            images = [Image(x, i*step, strip, i) for strip, x in enumerate((-separation/2, separation/2))
                      for i in range(-10, 11)]
            if gsd > detail/screen["pixels_across_feature"] or blur > screen["maximum_motion_blur_px"]:
                images = []
            groups = connected_images(images, width, length, screen["minimum_along_strip_overlap"],
                                      screen["minimum_across_strip_overlap"])
            min_views = screen["minimum_images_per_patch_in_one_component"]
            best = max((supported_area(g, width, length, min_views) for g in groups), default=0)
            pooled = supported_area(images, width, length, min_views)
            print(f"  strips {separation:g} m apart: {len(groups)} component(s); "
                  f"best mosaic {best:.2f}/48 m2; pooling without connectivity {pooled:.2f}/48 m2")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("camera_profile", type=Path)
    parser.add_argument("--study", type=Path, default=Path(__file__).resolve().parents[1]
                        / "missions" / "t2_rov_lass.study.json")
    args = parser.parse_args()
    run(json.loads(args.study.read_text()), json.loads(args.camera_profile.read_text()))
