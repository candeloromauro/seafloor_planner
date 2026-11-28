# Which parameter should I change?

These settings apply to the standalone native C++ planner. The Python research
pipeline does not read these profiles. There is no process-wide mutable state:
each run reads its profiles once and passes typed settings to the algorithms.
This also lets two vehicles or scenarios be compared in one application.

**Read or tune the profiles linked below.** Each bundled planning profile has
one source: the annotated `.jsonc` file. Older commands referencing these profiles
must use the current paths. Map-independent settings are in `config/shared/`;
map boundaries, coordinate systems and missions belong in `config/cases/<name>/`.
User-supplied strict JSON is still accepted, but no second copy is maintained or
looked up automatically.
Terrain and route outputs remain strict JSON. The equipment inventory retains
its separate per-value status and source records.

| Question | Profile and fields |
| --- | --- |
| Which part of the original map is trustworthy? | [Preparation example](../config/cases/Case1/preparation.jsonc): AOI, CRS, analysis resolution, resampling, hole filling. Use the profile for the actual map. |
| At what scale do I measure terrain? | [Analysis and segmentation](../config/shared/terrain_segmentation_reference.jsonc): smoothing, curvature, VRM window and BPI scales, slope/roughness/BPI class thresholds. |
| Should scales follow a sensor and vehicle instead? | Optional [physical scales](../config/shared/physical_scales_example.jsonc): altitude, FOV, samples, rate, speed, width, clearance and minimum physical feature. Its tuning group sets the resolution floor for local BPI. This optional profile overrides the feature scales, segmentation patch size/border, and merge area floor described in the README, **not** the regional swath setting. |
| How large and stable should patches be? | [Segmentation](../config/shared/terrain_segmentation_reference.jsonc), `segmentation`: patch scale, compactness, channels and consensus. Its `tuning` controls the seed, initialization and assignment iterations, sampling density, patch/centroid floors, search window and component-size factors. |
| How readily should small regions merge? | Same file, `merging`: area limits and boundary percentile. Its `tuning` controls passes and the penalty for absorbing into a different class: factor times a percentile of the current graph's edge strengths. Zero passes disables this forced-absorption stage only. |
| How should I survey a region of a particular class? | [Planning cleanup](../config/shared/planning_cleanup.jsonc), `class_policy`: each named class has a swath spacing fraction, heading offset from uphill aspect, altitude reduction and sensor-tilt rule. Separate mission limits on minimum altitude and maximum tilt remain in force. |
| When is a region too small, too narrow or worth splitting? | Same file: minimum lanes, margin on each side, line length, BPI splits and arm pruning. Its `tuning` includes slope weighting for heading, minimum length relative to spacing, cleanup passes, automatic contrast/arm-size coefficients, neighbor class preference and boundary-arm protection. Fixed split range and arm dimensions take precedence over their automatic estimates. |
| What makes a knoll worth a dedicated pass? | [Knolls](../config/shared/knolls_example.jsonc): physical gates, allowed classes and seed separation. `statistics` controls automatic prominence and descent limits (quantiles are **fractions**, not percentiles). `expansion` determines when to stop before a base joins surrounding terrain. `ranking` scores passing candidates and sets the duplicate distance. A stronger score alone cannot rescue a candidate that failed a gate. |
| Where and how should the uniform mission survey? | [Case 1 mission](../config/cases/Case1/global_route.jsonc): target polygon, gate, heading, spacing, maneuver buffer and minimum turn radius. |
| How should the vehicle change lanes? | In the same mission, `turn_mode` selects `planner_selected` (default), `adjacent_pivot` or `adjacent_wide`. The pivot option requires `pivot_vehicle_profile` (an equipment vehicle file, relative to the mission) to authorize stationary yaw and estimate its duration. The smooth modes retain the mission's moving-radius limit. |
| How much effort should the global route search spend? | [Shared route search](../config/shared/global_route_search.jsonc): direct and detour search, connector checks, fragment grouping, clipping extent and biarc trials. `exact_fallback_max_strips` counts **clipped fragments**, not nominal lanes. Set it to zero to disable the fallback; 12 is the compiled maximum. |
| Where are sensor and mounting specifications? | [Equipment profiles](equipment/README.md). These describe hardware, not algorithm weights; loading them alone does not apply their values to the analysis or routing CLI. |

## Example: test a different survey policy

For a 3 m swath, changing `class_policy.steep.spacing_fraction` from `0.65`
to `0.50` changes nominal steep-region spacing from 1.95 m to 1.50 m.
Leave `heading_offset_deg` at 90 for contour-parallel strips, or set it to 0
to test slope-parallel strips. Because spacing and heading also determine
which regions can accommodate enough lanes, this can change region ownership
as well as the final strip inventory. It does **not** change the spacing of the
independent uniform comparator, which comes from the route mission.

Make an experimental copy of the relevant reference profile, pass it using the
usual CLI argument, and choose a new output directory. Both the mission polygon
and the `routing_profile` path resolve relative to the mission file. For a
case-only search experiment, point its mission at a different search profile.
Inline search settings in older, self-contained missions still work; declaring
the same setting in both files is an error. No rebuild is required. Older profiles without the new
groups resolve to the original defaults; partial groups override only named
fields. Unknown keys, wrong types and out-of-range values are errors.

## Interpretation and provenance

The terrain manifest and route JSON report the resolved settings, including
old-profile defaults. The route output records separate hashes for the mission
file and, when supplied, its shared search profile. A percentile in the merge or cleanup profile uses 0--100; a
fraction in the knoll statistics profile uses 0--1. A spacing fraction is a
fraction of swath, **not** a guarantee of acoustic or optical overlap.

Not every number in the source is a survey parameter. Numerical tolerances,
unit conversions, Gaussian truncation and finite-difference stencils, curve
quadrature and polygon approximation precision, geometric containment/curvature
validation, and hard memory/index bounds stay fixed. Changing these would
change the numerical method or weaken validation. Connectivity definitions,
deterministic tie breaking, the class precedence and the order of the pipeline
stages are also part of the algorithm, not operator preferences.

Default-profile regression: all 159 terrain raster layers (pixel values and
georeferencing) and 42 tables on the three original and three simplified maps
matched the preceding routing/graph-fix run. The Case 1 uniform route retained
all 133 analytic pieces, the same planar checks and the same total length.
This is a software equivalence check, not evidence that the settings are optimal.
