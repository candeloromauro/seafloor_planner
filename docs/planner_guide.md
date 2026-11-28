# Seafloor Planner: native terrain analysis and survey routes

A standalone C++17 project extracted from `offline_cpp`. Two tools generate geometry:
`terrain_analyze` converts bathymetry into planning regions, optional knoll candidates
and unconnected survey strips; `global_route` builds a closed, planar lawn mower
from a mission polygon, including transfers and turns. The latter is the uniform
comparison route, not a terrain-adaptive route. A separate [multibeam screen](t1_multibeam_screen.md)
evaluates local acoustic geometry on an already specified sensor pose history.

No Python interpreter, Python package, sibling source checkout, or network
download is required to configure, build, test or run this stage. CMake, a C++17
compiler, Qt6 Core >= 6.2, and GDAL are required. GDAL must include GeoTIFF, MEM,
NetCDF (for the GRD example), and polygon validation support through GEOS. Tested
with AppleClang 21, Qt 6 and GDAL 3.11.4. Nothing is downloaded by CMake.

For settings and provenance, see the [parameter guide](parameter_guide.md).
The bundled planning profiles use `.jsonc`, with a comment beside each value.
[Shared settings](../config/shared/) define the method and equipment across maps.
[Case settings](../config/cases/) define where and how to run an individual survey.
Each file has one editable copy; strict JSON is also accepted for your own inputs.

## Build and first run

Run the following commands from the project root (the directory with `CMakeLists.txt`):

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
ctest --test-dir build --output-on-failure

./build/terrain/terrain_analyze \
  --input examples/Case1/simplified.tif \
  --config config/shared/terrain_segmentation_reference.jsonc \
  --cleanup config/shared/planning_cleanup.jsonc \
  --knolls config/shared/knolls_example.jsonc --strips \
  --output output/case1_simplified
```

Use `Case2` or `Case3` in the input path for the other simplified maps. Choose a
new output directory for each run. Existing directories are refused and
`manifest.json` is written last as the completion marker.

To start from the original raster rather than an already prepared DEM:

```sh
./build/terrain/terrain_analyze \
  --input examples/Case1/ZTopoInt.grd \
  --preparation config/cases/Case1/preparation.jsonc \
  --config config/shared/terrain_segmentation_reference.jsonc \
  --cleanup config/shared/planning_cleanup.jsonc \
  --output output/case1_raw
```

Optional `--physical config/shared/physical_scales_example.jsonc` derives the stage's
physical scales without Python. The example is explicitly provisional. Without
this flag, the analysis JSON supplies all numerical settings directly.

The original Case 2/3 grids can be supplied by absolute path with
`config/cases/Case2/preparation.jsonc` / `config/cases/Case3/preparation.jsonc`. They are not bundled.
Any other map needs its own preparation configuration; case geometry is not
hardcoded into the executable.

To reproduce the Case 1 uniform comparison route:

```sh
./build/routing/global_route --config config/cases/Case1/global_route.jsonc --output output/case1_global
```

Choose a new output directory. The tool writes `global_route.json` with ordered
analytic curves, lengths and planar checks. See the [routing verification record](verification/closed_global_route_20261119.md)
for geometry conventions, reference results and limitations. The
[routing and graph regression record](verification/route_and_graph_fixes_20261119.md)
describes the small-mission fallback and the six-map comparison.

**Uniform lane transitions.** Set `turn_mode` in the mission file or add
`--turn-mode adjacent_pivot` or `--turn-mode adjacent_wide` to the command.
The default, `planner_selected`, may skip lanes and return to them. The adjacent
modes visit consecutive occupied lanes, reverse the survey heading at each
lane and preserve every clipped fragment. They compare the four possible
traversals (which lane to start on, and in which direction) by total moving
distance, including the gate legs. A failed connection is reported; the
planner does not silently change modes or enlarge the maneuver area.

- **Pivot:** stop, yaw to the bearing of a straight transfer, move, stop and
  yaw onto the next strip. The vehicle profile must explicitly allow pivoting
  and have a controlled yaw axis. A schema-2 `stationary_yaw` piece has a
  body heading change and zero travel; spatial curvature is undefined.
  Estimated stationary time uses the lesser left/right yaw-rate and
  acceleration limits in a rest-to-rest rotation. Unknown limits yield unknown
  time. Translational braking, acceleration, tether and settling are not modeled.
- **Wide:** stay in forward motion; the planner checks tangent-matched Fermat
  turns against the minimum radius and the permitted area. It also tries an
  outward half-turn or a wider bulb when the lane spacing is too narrow. These
  are finite candidate families, not a guarantee of the shortest possible turn.

Survey length excludes all connections, including transfers across a notch.
The radius and containment checks describe the horizontal centerline, not the
swept vehicle hull. Regional sequencing and sonar qualification are separate.

## Native processing stages

1. **Preparation, when requested:** read a single-band raster, validate its CRS
   and elevation assumptions, project to the configured metric CRS and cell
   size, and apply the configured AOI. Median/mean/nearest resampling is explicit.
   Masking before resampling prevents the extrapolated frame from contaminating
   edge cells. Masking afterwards fixes the target pixel-centre support.
2. **Optional hole filling:** fill only small, enclosed, four-connected gaps
   inside the AOI with nearest valid elevations. Record filled cells separately.
   Open gaps at the boundary and excluded polygon holes remain excluded.
3. **Features:** smoothed elevation, slope, uphill aspect, metric height-Hessian
   eigenvalues, vector ruggedness measure (VRM), and bathymetric position index
   (BPI, broad minus local). Units and conventions are in the public headers.
4. **Policy and superpixels:** numeric masked SLIC, explicit support crop,
   policy consensus, and nodata-preserving local mode filtering.
5. **Initial macroregions:** adjacency-graph merging and small-region absorption.
   This is not the final morphology/lineability/arm-pruning stage.
6. **Optional cleanup:** attach `--cleanup config/shared/planning_cleanup.jsonc` to a
   merge run. Absorb small islands, smooth the terrain partition, merge regions
   below the strip-size criteria, split eligible contrasting BPI lobes, prune
   thin arms, smooth again and retest. The reference-compatible planning labels
   are retained. A separate layer identifies edge-connected pieces, each with
   its own terrain statistics, heading, strip-size estimates and parent ID.
7. **Knoll detection (`--knolls PROFILE`):** propose local maxima, resolve
   prominence and descent limits on the cropped DEM, and follow each connected
   base until expansion or the descent limit. Rank and deduplicate eligible
   candidates. `knoll_candidates.csv` records every candidate, its status,
   planning parent and dimensions. `knoll_cells.csv` retains the measured core
   and the separately buffered planning footprint; membership may overlap.
8. **Straight strips (`--strips`):** clip centred parallel lines to the same
   positive planning support globally and per edge-connected piece. The global
   direction is the long axis of a minimum-area enclosing rectangle; regions
   use their assigned headings and spacing. `survey_strips.csv` retains all
   segments, including short ones, in alternating lane order; both endpoints
   are projected world coordinates. `strip_summary.csv` counts distinct lanes
   with a sufficiently long uninterrupted segment. Piece 0 means global.
   This is not a connected route, and the straight-line comparison does not
   reserve knoll footprints or extend lines across the cropped AOI boundary.

The new GDAL preparation is **not numerically equivalent to the old Python
raster -> XYZ -> raster loader**. It is a separately tested input method. The
prepared-DEM path remains unchanged for translation-equivalence tests.

## Configuration boundaries

Use the [parameter guide](parameter_guide.md) to find the file that owns a setting.

**Adding a map:** create `config/cases/<name>/preparation.jsonc` with that map's
boundary and CRS, then supply its raster using `--input`. Add a `global_route.jsonc`
only when you have chosen that mission's gate and survey geometry. Reuse the
shared profiles rather than copying them into the new case. Only Case 1 currently
has a configured uniform route.

Relative AOI paths resolve from the preparation file, not the current working
directory. Missing/unknown settings and invalid units are errors. Elevation must
already be metres positive up; declaring this in JSON is an operator assumption,
not an automatic vertical-datum calibration. A missing source CRS requires an
explicit `source_crs`. The target CRS is always explicit and must use metres.

Physical derivation uses flat-bottom swath `2*h*tan(FOV/2)`, nominal spacing
`max(swath/samples, speed/rate)`, smoothing at least one cell, VRM scale at least
the vehicle width / clearance diameter, BPI scales linked to minimum feature
size, and an area floor `pi*clearance_radius^2`. `slic_patch_m` is an explicit
override, or null for `max(vehicle_width, min_feature)`. The manifest records the
inputs and complete resolved analysis configuration. Cell size remains explicit
in preparation: sensor sampling does not certify prior-map resolution.

Equipment loading is independent:

```sh
./build/equipment_config/equipment_inspect \
  --root config/shared/equipment --vehicle vehicles/rov_lass.json
```

Use `vehicles/lasauv.json` for LASAUV. Loading these files does not silently
replace the numerical analysis settings. Connecting confirmed mission/equipment
profiles to downstream planning is a later step.

## Outputs and reading order

Runs export the analysis DEM, intermediate feature/policy/SLIC rasters, initial
macroregion labels/classes, and a manifest containing effective settings, source
and AOI hashes, algorithm revisions and limitations. Preparation also exports
the unmasked display context, AOI mask, and interpolation mask. GeoTIFF outputs
can be opened directly in GIS software; plotting is not a runtime dependency.

Start reading at `terrain/src/main.cpp`, then `terrain/include/offline/` for
contracts and units. Continue through `preparation.cpp`, `physical_scales.cpp`,
`features.cpp`, `policy.cpp`, `slic.cpp`, `segmentation.cpp`, and `region_merge.cpp`.
Private headers in `src/` are intentional implementation helpers. Public headers
in `include/offline/` define APIs that an MB-System adapter can call.

For cleanup, start with `terrain/include/offline/planning_regions.hpp` and
`clean_regions()` in `terrain/src/planning_regions.cpp`. The corresponding file
prefixes are `macro_clean`, `planning`, and `piece`; each has labels, policy,
and a region CSV. Headings are axes (degrees counterclockwise from East, modulo
180 for comparison). `lawnmower_feasible` is a projected bounding-dimensions
test, not proof that contiguous strips fit. Use `piece_regions.csv` before path
synthesis and do not silently discard small pieces from coverage accounting.

## Verification and remaining limits

The [verification index](verification/README.md) lists the checks by stage and
identifies which results supersede earlier runs.

CTest covers equipment, analytic terrain, SLIC/merging, preparation/CRS/AOI/hole
invariants, physical scales, all three bundled simplified maps, and raw Case 1
through cleanup, knolls and straight strips. See the [cleanup review](verification/cleanup_review_20261117.md)
and [knoll and strip verification](verification/knolls_and_strips_20261119.md).
The [terrain edge-case verification](verification/terrain_edge_fixes_20261119.md) records
later corrections to support, feature selection, projected dimensions and lane margins.
No Python tests are collected by this project.
Optional Python-equivalence tools remain in the research checkout; use its
`OFFLINE_TERRAIN_BINARY` override to point them at this executable.

```sh
cmake -S . -B build-sanitize -DCMAKE_BUILD_TYPE=Debug -DOFFLINE_ENABLE_SANITIZERS=ON
cmake --build build-sanitize -j 4
ASAN_OPTIONS=detect_leaks=0 ctest --test-dir build-sanitize --output-on-failure
```

Leak detection is disabled in this macOS recipe; it is not a leak-free claim.
The [research index](related_work.md) links the earlier segmentation translation
review; [SLIC attribution and licence](../terrain/THIRD_PARTY_NOTICES.md) stay with the code.

Known limits: AOIs do not establish measured support; interpolation is not new
data; initial region area limits are merging heuristics, not guaranteed planning
constraints; feature boundary handling remains an assumption. Point-cloud input,
feature-specific tracks, connected regional routing and full mapping-product evaluation are not
included. This endpoint is suitable for development and comparison, not certified
vehicle operations or demonstrated survey improvement.
