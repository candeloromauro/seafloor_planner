# MB-System planning interface: parameter register

Working list for panel design, not an implemented interface or an operating specification.
Status: **selected** = agreed for the study and editable per mission; **provisional** = test assumption;
**open** = no agreed value. Do not treat an unknown as zero or as a pass.
The current experimental panel already selects a vehicle, displays the loaded equipment and
provides scalar speed, altitude, spacing and moving-turn radius for a 2-D preview. These
are not task acceptance checks. Organize the future panel around the following owners.

## Operator: common mission inputs

| Group | Fields and units | Behavior |
|---|---|---|
| Map and targets | Prior DEM and CRS/vertical reference; requested AOI, supported-data mask, required subareas/features/faces; exclusion zones and permitted transit/maneuver polygon | The requested target and known terrain are different layers. Turning outside the target does not create mapping credit outside it. |
| Equipment and tasks | Vehicle/profile revision, payload installation, enabled instruments and acquisition modes; mandatory/optional T1, T2, T3 with target assigned to each | Resolve compatible hardware from profiles. Do not let excellent acoustic coverage compensate for a missing photographic product. |
| Entry and exit | Start/finish positions, headings, height/depth reference, initial payload angle, return-to-start option | Charge entry, exit, turns and transfers to all candidate routes. |
| Offset | Standoff along a declared sensor ray or vertical altitude at a named vehicle reference (m), target and tolerance (m); pointing policy | Show the reference and direction alongside the value. Neither is minimum hull clearance. |
| Speed | **Constant**: target ground speed (m/s); **variable**: maximum survey ground speed (m/s); separate transit speed (m/s) | Mutually exclusive. Variable grants permission to slow on admissible segments; neither overrides profile minimum speed, acceleration or attitude/rate limits. |
| Survey-line heading | **Fixed**: operator enters the line bearing (degrees clockwise from grid north). **Optimized**: planner selects a bearing for the requested product; show the selected value and comparison with the fixed reference. | One selector, not two checkboxes. For a uniform survey use one line axis for the whole AOI. A region-adaptive proposal may choose axes by region, but score the complete connected route. Neither mode overrides gate headings, vehicle yaw or sensor pointing constraints. |
| Budget | Fixed maximum complete duration (min), or shortest duration meeting required coverage/gap limits; optional energy ceiling (Wh) only with a supported model | Use identical budgets and acquisition-on-transit rules for all alternatives. |
| Route generation | Automatic vs prescribed line spacing (m); **connection style** (stop and pivot, or continuous moving turn); **lane order** (adjacent, or selected by planner); minimum radius for moving turns (m); allowed feature passes (orbit/spiral, radial, oblique); acquisition on connectors (yes/no per sensor) | Offer pivots only for vehicles that can yaw in place. A zero-radius pivot is not a tiny moving arc. Charge yaw, braking and acceleration to the mission time; an ideal instantaneous clock is a diagnostic only. Lane order and turning style are independent, as in the [Case 1 ROV comparison](../results/case1_t2_pivots/README.md). |
| Operator edits | Select/reorder/lock subpaths, regenerate selected segments and affected links, compare with baseline; accept or revert proposal | Reassess the complete route after an edit. Preserve the old version and its assumptions. |

**Heading convention and status.** A lawnmower line axis is undirected: 150 and
330 degrees specify the same lines, not the same direction of travel. Display
the axis in [0, 180) degrees clockwise from projected grid north; convert to
the native counterclockwise-from-easting axis as `(90 - bearing) mod 180`.
Score the actual direction of travel and installed sensor pose on every pass.
The Case 1 T2 spacing runs both used a fixed native axis of 120 degrees
(panel bearing 150 degrees), not a task-score search. Terrain-derived regional
headings are candidates, not proof of optimality. In optimized mode retain the
tested bearings, complete time, task scores, clearance status and selection
reason. If no assessed admissible candidate fits the budget, say so; a
diagnostic ranking is not a recommendation to execute.

**Automatic uniform heading: proposed decision rule.** Keep the fixed reference
and a coarse sweep over [0, 180); add the AOI long axis, the downhill axis of
a plane fitted to known elevations inside the AOI, and its perpendicular
(contour) axis. An exactly flat plane has no fall line; a symmetric AOI may
have no unique long axis. Display the dip and plane fit alongside the candidate
directions: a weak plane fit is not evidence that any one heading is appropriate
throughout the survey. The [candidate generator](../scripts/mosaic_study/heading_candidates.py)
implements this first step offline. For each candidate, regenerate strips,
connections, sensor poses and full mission time. Screen clearance and budget
before ranking by the selected mapping product (for T2, largest connected
qualified mosaic); break equal scores by shorter time. Refine around competing
feasible headings and retain the fixed reference for comparison. No feasible
candidate means no executable recommendation. These are proposed panel
semantics, not a live auto-heading control.

## Operator: product and acceptance settings

| Product | Main input | Advanced criteria and diagnostics |
|---|---|---|
| T1 bathymetry | Target output grid (m), acoustic target area | Maximum sounding spacing along/across track (m); maximum full footprint major/minor axes (m); usable range/sector restrictions; required qualified fraction, largest gap (m²); local/absolute horizontal and depth uncertainty limits, confidence and reference frame. Current ROV and AUV targets are in the [ROV](t1_rov_lass.template.json) and [AUV](t1_dorado.template.json) templates. Passing coarse bins is a diagnostic, not product acceptance. |
| T2 mosaic | **Smallest feature width to distinguish (cm): 1 cm selected for now.** | Pixels required across that width (provisional); show derived maximum GSD (mm/pixel) read-only. Along-/across-strip overlap (%); maximum blur (px); usable illumination/range policy; minimum images per patch in **one** connected mosaic; required supported fraction (%), largest gap (m²), georeferencing tolerance (m). [T2 study settings](t2_rov_lass.study.json) distinguish fixture values from open limits. |
| T3 local 3-D model | Target feature and required faces; desired geometric detail (m) and reconstruction accuracy (m) | Image usability criteria as for T2, with task-specific values; minimum usable views per patch, acceptable intersection-angle interval (deg), minimum coverage for each face (%), completeness/gap limit. Report total and worst-face support; an unrepresented face is not a pass. Thresholds open. |

For T2 use `max_gsd = minimum_feature_width / pixels_across_feature` with consistent units.
Use the worse projected pixel dimension on slopes. Do not enter a second independent GSD
requirement when feature width is the source. Three pixels is a provisional geometric sampling
rule, not a guarantee of contrast, image registration, or centimetric positioning.

## Loaded from a profile, not re-entered per mission

- **Vehicle and payload:** controlled degrees of freedom; body dimensions and collision envelope/margin; vehicle-to-payload transform, joint axes, lever arms, attitude, tilt, speed and rate bounds; acceleration, moving-turn curvature; pose/tracking uncertainty; applicable energy model. Mission restrictions may tighten, not silently relax, these limits.
- **Camera and lights:** sensor IDs/models, active image size, intrinsics, underwater optics and poses, stereo baseline/synchronization, cadence, exposure/flash duration, illumination geometry and usable range. Show mode and provenance; camera hardware maximum frame rate is not survey cadence.
- **Sonar:** acoustic origin, mounting, sector and beam directions/count, beamwidths, ping timing, range limits, frequency/mode and relevant uncertainty/calibration. Show actual acquisition mode and distinguish nominal geometry from measured performance.

## Outputs, not operator knobs

Show baseline and proposal on the same target: complete route length, elapsed time by segment,
energy if modeled, task score/denominator, largest gap or least-supported face, gain at equal
budget, and maps of failure versus missing evidence. For clearance show witnessed margin
violations, positive modeled evidence, and unresolved portions over the **whole route**.
Show the speed schedule and why the planner changed it. Export the resolved inputs, units,
profile versions, score definition, and assumptions with the comparison. Keep numerical
evaluation settings (resolution, sampling phase and convergence checks) in the study record,
not the main operator panel.

## First T2 reference check

From the MBARI workspace, point the check at the sensor JSON in the C++ equipment library:

```sh
python3 -B docs/scripts/check_t2_flat_plane.py ~/cpp_projects/seafloor_planner/config/shared/equipment/sensors/camera_left.json
python3 -B -m unittest discover -s docs/scripts -p test_t2_flat_plane.py
```

Using the nominal nadir camera at 3 m, the geometric prediction is 2.724 mm/pixel.
The 1 cm study target passes at 2 or 3 pixels across the feature but fails at 4.
At 0.20 and 0.15 m/s the predicted forward overlaps are 88.5% and 91.4%.
On one fixed 48 m² test area, two strips separated by 2 m support 29.09 m² in
one component. At 6 m separation they support 42.19 m² if incorrectly pooled,
but only 21.09 m² in the best single mosaic. These are ideal flat-plane fixtures
with assumed illumination, not equal-time route comparisons or field results.
The analytical check is independent of a future terrain-aware C++ evaluator.
