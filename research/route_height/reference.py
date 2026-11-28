"""Python reference for the C++ component `height` (tool route_height).

Written to be checked against, not to be fast or to mirror the C++. Where a second
method exists it is used here:

  seabed and nominal height   the evaluator's own bilinear sampler
                              (scripts/mosaic_study/run.py, Terrain.sample)
  highest node under the box  by patches: a patch counts when its square meets the
                              rotated box (C++ tests nodes against a padded box)
  lowest profile              the definition, max over all stations (C++: two passes)
  time                        each step cut into short pieces, speed limits applied
                              piece by piece (C++: one closed form per step)
"""
import numpy as np

EDGE_TOLERANCE_M = 1e-9
RANGE_TOLERANCE_M = 1e-9
STATES = ("no_pose", "nominal", "lifted", "beyond_range", "unknown")


def wrapped(angle):
    """Angle step taken the short way round, as a size."""
    return np.abs(np.remainder(angle + np.pi, 2 * np.pi) - np.pi)


def nominal_height(terrain, east, north, heading, pitch, standoff):
    below = terrain.sample(east, north)[0]
    ahead = standoff * np.sin(pitch)
    target = terrain.sample(east + ahead * np.cos(heading), north + ahead * np.sin(heading))[0]
    return below, np.where(np.isfinite(below), target + standoff * np.cos(pitch), np.nan)


def box_reach(box, margin_h):
    return (np.hypot(box["length"] / 2 + margin_h, box["width"] / 2 + margin_h)
            + np.hypot(box["forward"], box["starboard"]))


def motion_allowance(east, north, heading, reach):
    moved = np.hypot(np.diff(east), np.diff(north)) + reach * wrapped(np.diff(heading))
    allowance = np.zeros(len(east))
    allowance[:-1] = moved
    allowance[1:] = np.maximum(allowance[1:], moved)
    return allowance


def highest_under_box(z, west, north_edge, cell, box, margin_h, east, north, heading, extra,
                      chunk=1500):
    """Highest node of every bilinear patch whose square meets the inflated box."""
    rows, cols = z.shape
    # Highest node of each patch; patch (r, c) spans nodes (r..r+1, c..c+1).
    patch_top = np.maximum(np.maximum(z[:-1, :-1], z[:-1, 1:]), np.maximum(z[1:, :-1], z[1:, 1:]))
    patch_top = np.where(np.isfinite(z[:-1, :-1]) & np.isfinite(z[:-1, 1:])
                         & np.isfinite(z[1:, :-1]) & np.isfinite(z[1:, 1:]), patch_top, np.nan)
    a = box["length"] / 2 + margin_h + extra
    b = box["width"] / 2 + margin_h + extra
    cosine, sine = np.cos(heading), np.sin(heading)
    centre_e = east + box["forward"] * cosine + box["starboard"] * sine
    centre_n = north + box["forward"] * sine - box["starboard"] * cosine
    half = cell / 2
    window = int(np.ceil((np.hypot(a, b).max() + cell) / cell)) + 2
    offsets = np.arange(-window, window + 1)
    result = np.full(len(east), np.nan)
    for start in range(0, len(east), chunk):
        part = slice(start, start + chunk)
        ce, cn = centre_e[part, None, None], centre_n[part, None, None]
        co, si = cosine[part, None, None], sine[part, None, None]
        aa, bb = a[part, None, None], b[part, None, None]
        # Patch nearest the box centre, then a window of patches around it.
        c0 = np.floor((centre_e[part] - west) / cell - 1).astype(int)[:, None, None]
        r0 = np.floor((north_edge - centre_n[part]) / cell - 1).astype(int)[:, None, None]
        pc = c0 + offsets[None, None, :]
        pr = r0 + offsets[None, :, None]
        dx = west + (pc + 1) * cell - ce       # patch centre minus box centre, east
        dy = north_edge - (pr + 1) * cell - cn  # and north
        spread = np.abs(co) + np.abs(si)
        meets = ((np.abs(dx) <= half + aa * np.abs(co) + bb * np.abs(si) + EDGE_TOLERANCE_M)
                 & (np.abs(dy) <= half + aa * np.abs(si) + bb * np.abs(co) + EDGE_TOLERANCE_M)
                 & (np.abs(dx * co + dy * si) <= aa + half * spread + EDGE_TOLERANCE_M)
                 & (np.abs(-dx * si + dy * co) <= bb + half * spread + EDGE_TOLERANCE_M))
        inside = (pr >= 0) & (pc >= 0) & (pr < rows - 1) & (pc < cols - 1)
        tops = np.where(inside, patch_top[pr.clip(0, rows - 2), pc.clip(0, cols - 2)], np.nan)
        unknown = (meets & ~np.isfinite(tops)).any(axis=(1, 2))
        highest = np.where(meets, np.nan_to_num(tops, nan=-np.inf), -np.inf).max(axis=(1, 2))
        if (meets[:, 0, :] | meets[:, -1, :] | meets[:, :, 0] | meets[:, :, -1]).any():
            raise RuntimeError("patch window too small")
        result[part] = np.where(unknown | ~np.isfinite(highest), np.nan, highest)
    return result


def lowest_profile(s, lower, grade, chunk=250):
    """max_j [ lower_j - grade |s_i - s_j| ], evaluated as written."""
    asked = np.isfinite(lower)
    if not asked.any():
        return np.full(len(s), np.nan)
    sj, lj = s[asked], lower[asked]
    height = np.empty(len(s))
    for start in range(0, len(s), chunk):
        part = slice(start, start + chunk)
        height[part] = (lj[None, :] - grade * np.abs(s[part, None] - sj[None, :])).max(axis=1)
    return height


def bridge_unbounded(s, lower, height):
    """Straight line across runs with no bound; level at the ends of the route."""
    height = height.copy()
    asked = np.flatnonzero(np.isfinite(lower))
    if len(asked) == 0:
        return height
    for i in np.flatnonzero(~np.isfinite(lower)):
        before, after = asked[asked < i], asked[asked > i]
        if len(before) == 0:
            height[i] = height[after[0]]
        elif len(after) == 0:
            height[i] = height[before[-1]]
        else:
            j, k = before[-1], after[0]
            span = s[k] - s[j]
            height[i] = height[j] + ((s[i] - s[j]) / span if span > 0 else 0.0) * (height[k] - height[j])
    return height


def classify(nominal, floor, lower, height, headroom):
    state = np.full(len(height), "lifted", dtype=object)
    state[height - nominal > headroom + RANGE_TOLERANCE_M] = "beyond_range"
    state[height == nominal] = "nominal"
    state[np.isnan(floor)] = "unknown"
    state[np.isnan(nominal)] = "no_pose"
    binding = np.full(len(height), "clearance", dtype=object)
    binding[height == nominal] = "standoff"
    binding[height > lower] = "grade"
    binding[np.isnan(lower)] = "none"
    return state, binding


def rest_to_rest(angle, rate, acceleration):
    angle = abs(angle)
    if angle == 0:
        return 0.0
    if angle * acceleration >= rate * rate:
        return angle / rate + rate / acceleration
    return 2 * np.sqrt(angle / acceleration)


def time_route(s, heading, pitch, height, motion, piece_m=0.005):
    """Arrival time at each station, with every moving step cut into short pieces."""
    length = np.diff(s)
    yaw, tilt = wrapped(np.diff(heading)), np.abs(np.diff(pitch))
    climb = np.nan_to_num(np.abs(np.diff(height)), nan=0.0)
    moving = length > 0
    safe = np.where(moving, length, 1.0)
    cap = np.full(len(length), np.inf)
    cap[moving] = motion["speed"] / np.hypot(1.0, climb[moving] / length[moving])
    for change, limit in ((climb, motion["max_vertical"]), (yaw, motion["yaw_rate"]),
                          (tilt, motion["pitch_rate"])):
        with np.errstate(divide="ignore"):
            cap = np.where(moving & (change > 0), np.minimum(cap, limit * safe / np.where(change > 0, change, 1.0)), cap)

    # Time on the spot, run by run.
    wait = np.zeros(len(length))
    stop = np.zeros(len(s), dtype=bool)
    stop[[0, -1]] = True
    i = 0
    while i < len(length):
        if moving[i]:
            i += 1
            continue
        j = i
        while j < len(length) and not moving[j]:
            j += 1
        yaw_time = rest_to_rest(yaw[i:j].sum(), motion["yaw_rate"], motion["yaw_acceleration"])
        tilt_time = rest_to_rest(tilt[i:j].sum(), motion["pitch_rate"], motion["pitch_acceleration"])
        if yaw[i:j].sum() > 0:
            wait[i:j] += yaw_time * yaw[i:j] / yaw[i:j].sum()
        if tilt[i:j].sum() > 0:
            wait[i:j] += tilt_time * tilt[i:j] / tilt[i:j].sum()
        wait[i:j] += climb[i:j] / motion["max_vertical"]
        if wait[i:j].sum() > 0:
            stop[i:j + 1] = True
        i = j

    # Fine nodes along the moving steps only; steps on the spot join their end nodes.
    pieces = np.where(moving, np.maximum(2, np.ceil(length / piece_m)), 0).astype(int)
    first = np.concatenate(([0], np.cumsum(pieces)))  # fine node index of each station
    total = first[-1] + 1
    piece_length = np.repeat(np.divide(length, pieces, out=np.zeros(len(length)), where=pieces > 0), pieces)
    piece_cap = np.repeat(cap, pieces)
    limit = np.full(total, np.inf)
    limit[:-1] = piece_cap
    limit[1:] = np.minimum(limit[1:], piece_cap)
    limit[first[stop]] = 0.0
    speed = limit.copy()
    accel = motion["acceleration"]
    step = 2 * accel * piece_length
    square = speed ** 2
    for k in range(total - 1):
        if square[k + 1] > square[k] + step[k]:
            square[k + 1] = square[k] + step[k]
    for k in range(total - 2, -1, -1):
        if square[k] > square[k + 1] + step[k]:
            square[k] = square[k + 1] + step[k]
    speed = np.sqrt(square)
    piece_time = 2 * piece_length / (speed[:-1] + speed[1:])
    fine_time = np.concatenate(([0.0], np.cumsum(piece_time)))
    moving_time = np.diff(fine_time[first])
    return np.concatenate(([0.0], np.cumsum(moving_time + wait))), float(moving_time.sum()), float(wait.sum())
