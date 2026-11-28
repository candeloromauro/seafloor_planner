"""Conservative, terrain-aware visibility bounds for a pitch-only sonar.

If ray-minus-terrain height decreases strictly along a ray, its constructed
3 m endpoint is its first intersection. Bilinear terrain gradients attain their
directional extrema at cell corners. Bounding those gradients over the reachable
view disk, including heading change between stations, gives an admissible tilt
interval. A backwards/forwards reachability pass anticipates restrictive terrain
and the required final tilt instead of attempting an instantaneous correction.
"""

import numpy as np


class VisibilityBounds:
    def __init__(self, terrain, distance, station_step, lookup_step, turn_radius, margin, max_tilt, minimum_vertical=0.):
        self.terrain, self.distance = terrain, distance
        self.step = station_step+lookup_step
        self.margin, self.max_tilt = margin, max_tilt
        self.minimum_vertical = minimum_vertical
        if not 0 < margin < 1 or turn_radius <= 0 or not 0 < max_tilt < 90:
            raise ValueError("Invalid visibility bound settings")
        if not 0 <= minimum_vertical < distance:
            raise ValueError("Point-altitude screen must be below the standoff")
        z, affine = terrain.z, terrain.affine
        gx0, gx1 = np.diff(z[:-1], axis=1)/affine.a, np.diff(z[1:], axis=1)/affine.a
        gy0, gy1 = np.diff(z[:, :-1], axis=0)/affine.e, np.diff(z[:, 1:], axis=0)/affine.e
        self.gx = np.stack((gx0, gx0, gx1, gx1), axis=-1)
        self.gy = np.stack((gy0, gy1, gy0, gy1), axis=-1)
        self.valid = terrain.valid[:-1, :-1] & terrain.valid[1:, :-1] & terrain.valid[:-1, 1:] & terrain.valid[1:, 1:]
        self.cell_x = terrain.x[:-1, :-1]+affine.a/2
        self.cell_y = terrain.y[:-1, :-1]+affine.e/2
        self.reach = distance+self.step+np.hypot(affine.a, affine.e)
        # Difference between two unit heading vectors with this angular bound.
        self.heading_error_factor = 2*np.sin(min(np.pi, self.step/turn_radius)/2)

    def at(self, xy, heading, limits):
        a = self.terrain.affine
        col, row = (~a)*tuple(xy)
        width = int(np.ceil(self.reach/min(a.a, -a.e)))+2
        i, j = int(row), int(col)
        sl = (slice(max(0, i-width), min(self.valid.shape[0], i+width+1)),
              slice(max(0, j-width), min(self.valid.shape[1], j+width+1)))
        mask = self.valid[sl] & ((self.cell_x[sl]-xy[0])**2+(self.cell_y[sl]-xy[1])**2 <= self.reach**2)
        if not np.any(mask):
            raise ValueError("No supported cells for visibility bounds")
        gx, gy = self.gx[sl][mask], self.gy[sl][mask]
        directional = gx*np.cos(heading)+gy*np.sin(heading)
        error = np.hypot(gx, gy)*self.heading_error_factor
        minimum, maximum = np.min(directional-error), np.max(directional+error)
        # d(clearance)/dr = -cos(beta) - sin(beta)*directional_slope.
        # Positive and negative pitch have different worst-case slopes.
        upper = np.degrees(np.arctan2(1-self.margin, max(0., -minimum)))
        lower = -np.degrees(np.arctan2(1-self.margin, max(0., maximum)))
        # Integrating the same worst-case clearance derivative gives a lower
        # bound on height above the terrain directly below the point sensor.
        # This necessary point screen is NOT full hull/payload clearance.
        def height_limit(k):
            return np.degrees(np.arccos(self.minimum_vertical/self.distance/np.hypot(1, k))-np.arctan(k))
        upper = min(upper, height_limit(max(0., -minimum)))
        lower = max(lower, -height_limit(max(0., maximum)))
        return max(limits[0], lower, -self.max_tilt), min(limits[1], upper, self.max_tilt)


def reachable_envelope(stations, lower, upper, rate_per_m, initial, final):
    """Tighten tilt intervals to admit the prescribed start and finish states."""
    lower, upper = np.array(lower, float).copy(), np.array(upper, float).copy()
    if not (lower[0] <= initial <= upper[0] and lower[-1] <= final <= upper[-1]):
        raise ValueError("Prescribed endpoint tilt violates conservative visibility bounds")
    lower[0] = upper[0] = initial
    lower[-1] = upper[-1] = final
    for indices in (range(1, len(stations)), range(len(stations)-2, -1, -1)):
        for i in indices:
            j = i-1 if indices.step > 0 else i+1
            change = rate_per_m*abs(stations[i]-stations[j])
            lower[i] = max(lower[i], lower[j]-change)
            upper[i] = min(upper[i], upper[j]+change)
            if lower[i] > upper[i]+1e-9:
                raise ValueError("No slew-bounded visible tilt schedule with prescribed endpoint poses")
    return lower, upper


def make_schedule(pieces, terrain, mission, profile, geometry, settings, lookup=None):
    # Lazy import avoids a cycle with the reporting adapter.
    from case1_route_report import sample_pieces
    if lookup is None:
        points, headings, _ = sample_pieces(pieces, settings["curve_lookup_step_m"])
        stations = np.r_[0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    else:
        points, headings, stations = lookup
    # Use the same station coordinate as integration; independently sampled
    # chord lengths accumulate different errors over hundreds of turns.
    ids = np.unique(np.r_[0, np.searchsorted(stations, np.arange(0, stations[-1], settings["visibility_schedule_step_m"])), len(stations)-1])
    points, headings, stations = points[ids], headings[ids], stations[ids]
    tilt = profile["mounting"]["nominal_pose_model"]["payload_tilt"]
    rate_per_m = tilt["maximum_tilt_rate_deg_s"]/mission["survey"]["nominal_speed_mps"]*settings["schedule_slew_fraction"]
    if not 0 < settings["schedule_slew_fraction"] < 1:
        raise ValueError("Schedule slew fraction must leave positive discretization margin")
    distance = mission["survey"]["nominal_offset_m"]
    bounds = VisibilityBounds(terrain, distance, settings["visibility_schedule_step_m"],
              settings["curve_lookup_step_m"], profile["vehicle"]["nominal_planning_envelope"]["minimum_turn_radius_m"],
              settings["visibility_derivative_margin_fraction"], settings["maximum_view_tilt_deg"],
              profile["vehicle"]["nominal_planning_envelope"]["minimum_hull_clearance_m"])
    intervals = np.array([bounds.at(p, h, tilt["limits_deg"]) for p, h in zip(points, headings)])
    initial = mission["route"]["entry_payload_tilt_deg"]
    lower, upper = reachable_envelope(stations, intervals[:, 0], intervals[:, 1], rate_per_m, initial, initial)
    beta, desired = np.full(len(points), initial), np.full(len(points), initial)
    normal_options = geometry["terrain_normal"]
    for i in range(1, len(points)):
        # The previous planned attitude identifies a supported viewed point;
        # its fitted normal is a preference, subordinate to visibility and slew.
        viewed = points[i]+distance*np.sin(np.radians(beta[i-1]))*np.array([np.cos(headings[i]), np.sin(headings[i])])
        normal, _ = terrain.normal(viewed, normal_options["radius_m"], normal_options["min_valid_samples"])
        desired[i] = np.clip(np.degrees(np.arctan2(normal[0]*np.cos(headings[i])+normal[1]*np.sin(headings[i]), -normal[2])), *tilt["limits_deg"])
        change = rate_per_m*(stations[i]-stations[i-1])
        beta[i] = np.clip(desired[i], max(lower[i], beta[i-1]-change), min(upper[i], beta[i-1]+change))
    return stations, beta, {"schedule_station_count": len(points), "maximum_schedule_slew_deg_per_m": rate_per_m,
                "visibility_bound_minimum_upper_tilt_deg": float(intervals[:, 1].min()),
                "visibility_bound_maximum_lower_tilt_deg": float(intervals[:, 0].max()),
                "station_fraction_modified_from_normal_preference": float(np.mean(np.abs(beta-desired) > 1e-3)),
                "minimum_point_vertical_altitude_screen_m": bounds.minimum_vertical,
                "definition": "offline_preview_schedule_monotone_ray_clearance_sufficient_condition_not_closed_loop_tracking"}
