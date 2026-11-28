# Planning region cleanup: implementation and review, 2026-11-17

## What is verified

The reference terrain/survey partition algorithms now run without Python.
The research checkout's `scripts/verify_cpp_cleanup.py` evaluates the original
Python functions on exactly the same input feature, support and initial-label
rasters as C++. It checks IDs and classes cell by cell, headings modulo 180,
summary values with numerical tolerances, and the connected-piece partition.
The earlier reference checks exercise upstream features, SLIC and merging.
Native CTest also exercises the standalone CLI, physical scales, reprojection,
equipment, configuration rejection and separate morphology/split/merge fixtures.

The table uses the same explicit numerical analysis and cleanup profile across
all six runs: 0.5 m pixels, 3 m planning swath, two lines and 5.5 m minimum
along-track extent. No optional physical-scale overrides were applied in this
comparison. The raw cases start from native GDAL preparation; this is not a
test of equivalence to legacy XYZ regridding.

| Input | Initial | Clean terrain | Planning | Edge-connected pieces | Pieces below strip-size criteria |
|---|---:|---:|---:|---:|---:|
| Simplified boulder | 25 | 20 | 20 | 20 | 0 |
| Simplified canyon | 13 | 8 | 8 | 10 | 1 |
| Simplified vents | 21 | 21 | 20 | 20 | 0 |
| Original boulder | 30 | 25 | 25 | 27 | 0 |
| Original canyon | 23 | 18 | 23 | 26 | 1 |
| Original vents | 45 | 45 | 45 | 46 | 0 |

These are the results of this profile, not a reproduction of the paper's
mission configuration. The simplified terrains were fitted to the originals;
agreement is software verification, not independent scientific validation.

## Findings

1. All planning parents passed the bounding-dimensions test, yet two canyon
   pieces failed when assessed independently. The original canyon has a 0.5 m2
   patch (parent 26, piece 23); the simplified canyon has a 15.75 m2 patch
   (parent 7, piece 5) with 4.86 m available vs 5.5 m required. A parent ID is
   a policy grouping, not necessarily one navigable footprint. The extra piece
   raster uses four-connectivity, so a corner touch is not a connecting corridor.
   Each piece gets a new heading and a parent link; no cells are reassigned or
   dropped. Even a passing piece can be concave or have holes.
2. The original canyon triggered five signed-BPI children; its simplified
   analogue triggered none under the same settings. Inspect these cases together
   before changing thresholds. Split counts alone do not measure quality.
3. Prepared DEMs now reject explicitly non-metre elevation bands; absent
   vertical units or direction remain operator assumptions. Hole filling now
   validates AOI storage, and its output distinguishes valid unfilled cells (0),
   interpolated cells (1), and outside support (nodata). The old flag export used
   class-style zero nodata and could hide every valid zero from GIS readers.
4. The slope-policy axial heading is uphill/downhill for Flat/Gentle and
   contour-aligned for Steep/Ridge-Valley. These are class priors, not optimized
   routes. A perfectly flat region has no physically preferred slope heading;
   its reported zero is a fallback. Flat/Gentle tilt suggestions are clamped
   to the configured cap here, including when lower than the Python presets.
5. Remaining limits: the cleanup follows the reference's bounded passes and
   per-pass candidate ordering; it is not a global shape optimizer. A minimum
   of one line disables the whole-region absorption pass, not the feasibility
   diagnostics. Adjacency and AOI boundary policies, ties and smoothing affect
   small fragments. SLIC initialization and per-region morphology are in-memory
   and have not been benchmarked on large survey mosaics. Equipment profile
   structural validity is not calibration, tracking or collision validation.

## Reproduction and next test

Run the examples in the [planner guide](../planner_guide.md#build-and-first-run). For the optional cross-language
comparison, run `./bin/python scripts/verify_cpp_cleanup.py RUN_DIR ...` from
`offline_cpp` in its research environment. The retained six run directories are
under `offline_cpp/output/planning_region_review_20261117/`.

Before using feasibility as a mission gate, intersect parallel lines with each
edge-connected piece at its recommended heading and spacing. Measure continuous
in-region strip lengths, count those exceeding the length minimum, and report
any unserved area. This directly tests the assumption that a bounding extent
can stand in for actual strips, without adding routing, connectors or knolls.
