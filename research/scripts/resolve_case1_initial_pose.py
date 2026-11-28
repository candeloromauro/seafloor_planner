"""Resolve a study-only initial LASS pose; this is not a route or safety evaluator."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import rasterio
from rasterio.features import geometry_mask
from rasterio.warp import transform_geom
from shapely.geometry import LineString, Point, shape


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ry(degrees):
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def body_to_world(pose):
    h, roll = np.radians([pose["heading_deg"], pose["roll_deg"]])
    level = np.array([[np.sin(h), np.cos(h), 0],
                      [np.cos(h), -np.sin(h), 0], [0, 0, -1]])
    cr, sr = np.cos(roll), np.sin(roll)
    rx = np.array([[1, 0, 0], [0, cr, -sr], [0, sr, cr]])
    return level @ ry(pose["pitch_deg"]) @ rx


def rotation(value):
    matrix = np.asarray(value, float)
    if (matrix.shape != (3, 3) or not np.isfinite(matrix).all()
            or not np.allclose(matrix.T @ matrix, np.eye(3), atol=1e-10, rtol=0)
            or not np.isclose(np.linalg.det(matrix), 1, atol=1e-10, rtol=0)):
        raise ValueError("Mounting orientation must be a proper rotation matrix")
    return matrix


def vector(value):
    result = np.asarray(value, float)
    if result.shape != (3,) or not np.isfinite(result).all():
        raise ValueError("Lever arm must contain three finite coordinates in metres")
    return result


def validate_geometry(geometry):
    expected = {
        ("reference_conventions", "body_axes"): "forward_starboard_down",
        ("reference_conventions", "world_axes"): "east_north_up",
        ("reference_conventions", "translation_units"): "m",
        ("reference_conventions", "angle_units"): "degrees",
        ("terrain_surface", "interpolation"): "bilinear_between_DEM_cell_centers",
        ("terrain_surface", "extrapolation"): "forbidden",
        ("terrain_normal", "estimator"): "ordinary_least_squares_z_equals_a_dx_plus_b_dy_plus_c",
        ("terrain_normal", "center"): "first_viewed_terrain_intersection_not_vehicle_projection",
        ("terrain_normal", "neighborhood_shape"): "horizontal_metric_disk",
        ("terrain_normal", "sample_weights"): "uniform",
        ("terrain_normal", "required_design_rank"): 3,
        ("initial_pose_solver", "method"): "damped_fixed_point_for_tilt_with_bilinear_surface_height_and_independent_first_hit_check",
        ("initial_pose_solver", "first_hit_method"): "piecewise_quadratic_ray_minus_bilinear_surface_over_crossed_interpolation_cells",
    }
    for (group, field), value in expected.items():
        if geometry[group][field] != value:
            raise ValueError(f"Unsupported study option: {group}.{field}")
    if not np.array_equal(geometry["reference_conventions"]["tilt_axis_in_pivot_zero_frame"], [0, 1, 0]):
        raise ValueError("Only starboard-axis articulation is implemented")
    normal, solver, time = geometry["terrain_normal"], geometry["initial_pose_solver"], geometry["time_discretization"]
    positive = [normal["radius_m"], *normal["sensitivity_radii_m"], solver["angle_convergence_deg"],
                solver["range_check_tolerance_m"], time["integration_step_s"], time["convergence_check_step_s"]]
    if not all(np.isfinite(x) and x > 0 for x in positive):
        raise ValueError("Scales, time steps and tolerances must be finite and positive")
    if not isinstance(normal["min_valid_samples"], int) or normal["min_valid_samples"] < 3:
        raise ValueError("Plane fit needs at least three samples")
    if not isinstance(solver["max_iterations"], int) or solver["max_iterations"] < 1:
        raise ValueError("Invalid iteration budget")
    if not np.isfinite(solver["initial_tilt_guess_deg"]):
        raise ValueError("Invalid initial solver guess")


class Terrain:
    def __init__(self, dem, affine, support, area):
        if affine.b != 0 or affine.d != 0 or affine.a <= 0 or affine.e >= 0:
            raise ValueError("Expected north-up metric DEM")
        self.z, self.affine, self.area = dem, affine, area
        self.valid = support & np.isfinite(dem)
        rr, cc = np.indices(dem.shape)
        self.x = affine.c + (cc + 0.5) * affine.a
        self.y = affine.f + (rr + 0.5) * affine.e

    def height(self, xy):
        if not self.area.covers(Point(xy)):
            raise ValueError("Ray/query leaves the study AOI")
        col, row = np.asarray((~self.affine) * tuple(xy)) - 0.5
        i, j = int(np.floor(row)), int(np.floor(col))
        if i < 0 or j < 0 or i + 1 >= self.z.shape[0] or j + 1 >= self.z.shape[1]:
            raise ValueError("No complete interpolation cell")
        if not self.valid[i:i+2, j:j+2].all():
            raise ValueError("Interpolation cell contains unsupported terrain")
        u, v = col - j, row - i
        block = self.z[i:i+2, j:j+2]
        return float((1-v) * ((1-u)*block[0, 0] + u*block[0, 1])
                     + v * ((1-u)*block[1, 0] + u*block[1, 1]))

    def normal(self, xy, radius, minimum):
        if radius <= 0:
            raise ValueError("Normal-fit radius must be positive")
        disk = (self.x-xy[0])**2 + (self.y-xy[1])**2 <= radius**2
        valid = disk & self.valid
        if valid.sum() < minimum:
            raise ValueError("Insufficient valid plane-fit samples")
        a = np.column_stack((self.x[valid]-xy[0], self.y[valid]-xy[1], np.ones(valid.sum())))
        fit, _, rank, _ = np.linalg.lstsq(a, self.z[valid], rcond=None)
        if rank != 3:
            raise ValueError("Plane-fit samples are collinear")
        inward = np.array([fit[0], fit[1], -1.0])
        inward /= np.linalg.norm(inward)
        return inward, {"sample_count": int(valid.sum()),
                        "available_sample_fraction": float(valid.sum()/disk.sum()),
                        "fit_rms_m": float(np.sqrt(np.mean((a @ fit-self.z[valid])**2))),
                        "design_condition_number": float(np.linalg.cond(a)),
                        "east_north_gradient": fit[:2].tolist()}

    def first_hit(self, position, direction, max_range):
        end = position + max_range * direction
        horizontal = (Point(position[:2]) if np.linalg.norm(end[:2]-position[:2]) < 1e-12
                      else LineString([position[:2], end[:2]]))
        if not self.area.covers(horizontal):
            raise ValueError("Viewing ray crosses outside the AOI")
        if position[2] <= self.height(position[:2]):
            raise ValueError("Sonar origin is on or below the terrain")
        start = np.asarray((~self.affine) * tuple(position[:2])) - 0.5
        delta = np.array([direction[0]/self.affine.a, direction[1]/self.affine.e])
        breaks = [0.0, float(max_range)]
        for origin, velocity in zip(start, delta):
            if abs(velocity) < 1e-14:
                continue
            lo, hi = sorted([origin, origin + max_range*velocity])
            for k in range(int(np.floor(lo))+1, int(np.ceil(hi))):
                t = (k-origin)/velocity
                if 0 < t < max_range:
                    breaks.append(float(t))
        breaks = sorted(set(breaks))

        # Along a straight ray, each bilinear cell gives a quadratic height
        # difference. Solve each interval rather than stepping over an occluder.
        def clearance(t):
            p = position + t*direction
            return p[2] - self.height(p[:2])

        for left, right in zip(breaks[:-1], breaks[1:]):
            c = clearance(left)
            mid, end_value = clearance((left+right)/2), clearance(right)
            a = 2*(end_value+c-2*mid)
            b = end_value-c-a
            if abs(a) < 1e-11:
                roots = [-c/b] if abs(b) >= 1e-11 else ([0.0] if abs(c) < 1e-11 else [])
            else:
                roots = np.roots([a, b, c])
            hits = [float(np.real(u)) for u in roots
                    if abs(np.imag(u)) < 1e-9 and -1e-9 <= np.real(u) <= 1+1e-9]
            if hits:
                return left + np.clip(min(hits), 0, 1)*(right-left)
        raise ValueError("No first intersection within the requested range")


def solve_pose(terrain, pose, geometry, distance, limits, radius):
    validate_geometry(geometry)
    mounting, options = geometry["mounting"], geometry["initial_pose_solver"]
    world = body_to_world(pose)
    pivot_axes = rotation(mounting["pivot_zero_axes_in_body_rotation_matrix"])
    sonar_axes = rotation(mounting["sonar_axes_in_tilted_pivot_rotation_matrix"])
    pivot = vector(mounting["body_to_pivot_translation_body_m"])
    sonar = vector(mounting["pivot_to_sonar_translation_tilted_pivot_m"])
    origin_xy = np.array([pose["easting_m"], pose["northing_m"]])
    low, high = limits
    damping, tolerance = options["damping"], options["angle_convergence_deg"]
    if not (np.isfinite([damping, tolerance, distance, low, high, radius]).all()
            and 0 < damping <= 1 and tolerance > 0 and distance > 0 and low < high):
        raise ValueError("Invalid solver or articulation settings")

    def at_angle(beta):
        tilted = pivot_axes @ ry(beta)
        offset = world @ (pivot + tilted @ sonar)
        direction = world @ tilted @ sonar_axes @ np.array([0.0, 0.0, 1.0])
        xy = origin_xy + offset[:2] + distance*direction[:2]
        height = terrain.height(xy)
        normal, fit = terrain.normal(xy, radius, geometry["terrain_normal"]["min_valid_samples"])
        return offset, direction, xy, height, normal, fit

    def best_angle(normal):
        n = pivot_axes.T @ world.T @ normal
        v = sonar_axes @ np.array([0.0, 0.0, 1.0])
        a, b = n[0]*v[0]+n[2]*v[2], n[0]*v[2]-n[2]*v[0]
        theta = float(np.degrees(np.arctan2(b, a)))
        candidates = [low, high]
        candidates += [theta+360*k for k in range(int(np.ceil((low-theta)/360)),
                                                  int(np.floor((high-theta)/360))+1)]
        return max(candidates, key=lambda t: float(n @ ry(t) @ v))

    beta = float(np.clip(options["initial_tilt_guess_deg"], low, high))
    for iteration in range(1, options["max_iterations"]+1):
        offset, direction, xy, height, normal, fit = at_angle(beta)
        target = best_angle(normal)
        if abs(target-beta) <= tolerance:
            break
        beta += damping * (target-beta)
    else:
        raise ValueError("Coupled terrain/tilt iteration did not converge")
    body = np.array([*origin_xy, height-distance*direction[2]-offset[2]])
    sensor = body + offset
    first_range = terrain.first_hit(sensor, direction, distance)
    if abs(first_range-distance) > options["range_check_tolerance_m"]:
        raise ValueError("Requested endpoint is hidden by an earlier terrain intersection")
    return {"normal_radius_m": radius, "body_reference_world_enu_m": body.tolist(),
            "sonar_world_enu_m": sensor.tolist(), "initial_lass_tilt_deg": beta,
            "view_direction_world_enu": direction.tolist(), "viewed_terrain_world_enu_m": [*xy, height],
            "first_intersection_range_m": float(first_range),
            "sensor_vertical_altitude_m": float(sensor[2]-terrain.height(sensor[:2])),
            "residual_plane_incidence_deg": float(np.degrees(np.arccos(np.clip(direction @ normal, -1, 1)))),
            "pointing_fixed_point_residual_deg": abs(target-beta),
            "iterations": iteration, "plane_fit": fit,
            "meaning": "virtual_study_pose_not_installed_vehicle_pose_or_clearance"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mission", type=Path,
                        default=Path(__file__).resolve().parents[1]/"missions/case1_t1_rov_lass.json")
    args = parser.parse_args()
    mission_path = args.mission.resolve()
    mission = json.loads(mission_path.read_text())

    def resolve(value):
        return (mission_path.parent / value).resolve()

    geometry_path = resolve(mission["study_geometry"]["path"])
    profile_path = resolve(mission["equipment_profile"]["path"])
    for path, expected in [(geometry_path, mission["study_geometry"]["sha256"]),
                           (profile_path, mission["equipment_profile"]["sha256"]),
                           (resolve(mission["map"]["analysis_dem_path"]), mission["map"]["analysis_dem_sha256"]),
                           (resolve(mission["target"]["analysis_mask_path"]), mission["target"]["analysis_mask_sha256"])]:
        if digest(path) != expected:
            raise ValueError(f"Input changed; review references before resolving: {path}")
    geometry, profile = json.loads(geometry_path.read_text()), json.loads(profile_path.read_text())
    if (geometry["model_id"] != mission["study_geometry"]["model_id"]
            or geometry["revision"] != mission["study_geometry"]["revision"]
            or geometry["schema_version"] != "0.1"):
        raise ValueError("Unsupported study model")
    validate_geometry(geometry)
    if mission["route"]["entry_pose"] != mission["route"]["exit_pose"]:
        raise ValueError("This resolver expects a common start/finish pose")
    if not np.array_equal(profile["mounting"]["nominal_pose_model"]["central_viewing_direction_sensor_frame"], [0, 0, 1]):
        raise ValueError("Unsupported central viewing convention")
    ping_rate = profile["multibeam"]["nominal_acquisition_model"]["ping_rate_hz"]
    for key in ("integration_step_s", "convergence_check_step_s"):
        steps_per_ping = 1/(ping_rate * geometry["time_discretization"][key])
        if steps_per_ping < 1 or not np.isclose(steps_per_ping, round(steps_per_ping)):
            raise ValueError("Selected integration step must divide the ping interval")
    feature = json.loads(resolve(mission["target"]["aoi_geometry_path"]).read_text())["features"][0]
    crs = mission["map"]["metric_planning_crs"]
    polygon = transform_geom("EPSG:4326", crs, feature["geometry"])
    with rasterio.open(resolve(mission["map"]["analysis_dem_path"])) as ds:
        if ds.crs.to_string() != crs:
            raise ValueError("Unexpected terrain CRS")
        dem, affine = ds.read(1, masked=True).filled(np.nan), ds.transform
    with rasterio.open(resolve(mission["target"]["analysis_mask_path"])) as ds:
        if ds.transform != affine or ds.shape != dem.shape:
            raise ValueError("Support mask does not match the DEM")
        support = ds.read(1) > 0
    support &= geometry_mask([polygon], dem.shape, affine, invert=True)
    terrain = Terrain(dem, affine, support, shape(polygon))
    limits = profile["mounting"]["nominal_pose_model"]["payload_tilt"]["limits_deg"]
    pose, distance = mission["route"]["entry_pose"], mission["survey"]["nominal_offset_m"]
    radii = [geometry["terrain_normal"]["radius_m"], *geometry["terrain_normal"]["sensitivity_radii_m"]]
    results = [solve_pose(terrain, pose, geometry, distance, limits, radius) for radius in radii]
    nominal = results[0]
    stored_z, stored_beta = pose["elevation_m"], mission["route"]["entry_payload_tilt_deg"]
    matches = (stored_z is not None and stored_beta is not None
               and abs(stored_z-nominal["body_reference_world_enu_m"][2]) < geometry["initial_pose_solver"]["range_check_tolerance_m"]
               and abs(stored_beta-nominal["initial_lass_tilt_deg"]) < geometry["initial_pose_solver"]["angle_convergence_deg"])
    report = {"mission_id": mission["mission_id"], "status": "initial_virtual_pose_resolved_not_route_validated",
              "mission_sha256": digest(mission_path), "study_geometry_sha256": digest(geometry_path),
              "profile_sha256": digest(profile_path), "resolver_sha256": digest(Path(__file__)),
              "analysis_dem_sha256": mission["map"]["analysis_dem_sha256"],
              "area_geojson_sha256": digest(resolve(mission["target"]["aoi_geometry_path"])),
              "analysis_mask_sha256": mission["target"]["analysis_mask_sha256"],
              "nominal": nominal, "normal_radius_sensitivity": results[1:],
              "stored_mission_pose_matches": bool(matches),
              "time_step_sensitivity_performed": False,
              "limitations": ["virtual_zero_offsets_not_installed_calibration", "no_hull_clearance_or_route_evaluation",
                              "coarse_prior_not_5cm_validation", "vertical_datum_and_measured_support_unconfirmed"]}
    output = resolve(mission["evaluation"]["initial_pose_resolution"]["result_path"])
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
