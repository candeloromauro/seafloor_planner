# Clearance map: where can the vehicle hold its standoff?

`clearance_map` answers one question from the prior DEM alone, before any route
exists: **with the sensor at its nominal standoff above a node and the vehicle on a
given heading, does the whole vehicle box keep its margins from the mapped seabed?**
Where it does not, it says how much the sensor must rise, and whether that rise still
leaves the product usable.

It is a static, per-pose screen with a level box. It is a necessary condition for a
route. It is not a swept-volume check, it carries no navigation error beyond the
margins you give it, and it knows nothing the DEM does not contain.

## Model

The vehicle and payload are one box, located from the sensor reference in the body
frame (x forward, y starboard, z down). With the sensor reference above node `x` and
heading `psi`, the margins hold if and only if the sensor reference is at or above

```
floor(x, psi)  = z(x) + relief(x, psi) + b + m_v
relief(x, psi) = max over u in R_psi of z(x + u)  -  z(x)
```

- `R_psi` is the box footprint, inflated by the horizontal margin `m_h` and rotated to `psi`.
- `b` is how far the box bottom lies below the sensor reference; `m_v` is the vertical margin.
- The maximum is a grey-scale dilation of the DEM by the rotated rectangle.

The **relief under the box** depends only on the map, the horizontal box and the
heading. Everything vertical is then a threshold on it. With nominal standoff `s0`
and product range ceiling `r_max`:

| Class (raster code) | Condition | Meaning |
| --- | --- | --- |
| nominal (1) | `relief <= s0 - b - m_v` | the nominal standoff is clear |
| liftable (2) | otherwise, `relief <= r_max - b - m_v` | clear only above nominal, product still usable |
| unreachable overhead (3) | `relief > r_max - b - m_v` | no clear height keeps the product |
| unknown (4) | the map does not support the whole inflated box | never assumed clear |
| outside (0) | no DEM value | raster nodata |

`s0 - b - m_v` is the **standoff reserve**. On a plane of slope `alpha`, with `delta`
the angle between heading and upslope, the nominal standoff is clear if and only if

```
tan(alpha) <= (s0 - b - m_v) / ((L/2 + m_h) |cos delta| + (W/2 + m_h) |sin delta|)
```

For the provisional ROV box (4.0 x 2.5 m, `b` = 0.5 m) at 3 m with 1 m margins this
is 26.6 degrees heading upslope, 33.7 degrees along the contour and 21.8 degrees at
the worst heading. `summary.json` reports these three angles for the settings used.

**Support.** `bilinear` (default) takes every node of each bilinear DEM patch the
rectangle touches, so the maximum bounds the bilinear surface from above. `nodal`
takes only nodes inside the rectangle and can miss the patch under a box edge. On
the Case 1 example the conservative rule costs about 4 points of nominal area.

## Build and run

The component builds with the planner once the root `CMakeLists.txt` contains
`add_subdirectory(clearance)` after `add_subdirectory(terrain)`. Until then it
configures on its own, from the project root, in a separate build directory:

```sh
cmake -S clearance -B build_clearance -DCMAKE_BUILD_TYPE=Release
cmake --build build_clearance -j
ctest --test-dir build_clearance

./build_clearance/clearance_map \
  --dem examples/Case1/simplified.tif \
  --envelope config/shared/equipment/geometry/rov_assembly_box.json \
  --margin-horizontal 1.0 --margin-vertical 0.5 \
  --standoff 3.0 --max-range 3.67 \
  --output output/clearance_case1_rov
```

- **DEM:** north-up, square pixels, projected metre CRS (same reader as `terrain_analyze`).
- **Envelope:** a `planning_box_envelope` file. The two shipped boxes are provisional
  study dimensions, and the summary carries that status.
- **Margins, standoff, range ceiling:** always explicit. Nothing is taken silently
  from the equipment inventory. 3.67 m is the camera range that still puts 3 pixels
  on 1 cm; 5.73 m is the nadir multibeam range for a 10 cm by 5 cm footprint.
- **Headings:** degrees counterclockwise from grid East, every `--heading-step`
  (default 15). Half a turn for a box centred on the sensor reference, a full turn
  otherwise, because an offset box is not the same after reversing.
- The output directory must not exist. `summary.json` is written last.

## Outputs

| File | Content |
| --- | --- |
| `relief_best_fixed_heading.tif` | relief under the box [m] at the best single heading |
| `lift_best_fixed_heading.tif` | rise needed above the nominal standoff [m] |
| `floor_best_fixed_heading.tif` | lowest admissible sensor elevation [m] |
| `classes_best_fixed_heading.tif` | class codes at the best single heading |
| `classes_per_cell_best_heading.tif` | class codes if the heading could be chosen per node |
| `heading_per_cell_least_relief.tif` | heading [deg] with the least relief at each node |
| `relief_heading_DDD.DDD.tif` | with `--per-heading`: relief for every heading |
| `summary.json` | settings, file hashes, node counts and fractions for every heading |

The best single heading has the most nominal nodes, then the fewest unreachable
ones. The per-node heading is an upper bound on what heading choice can buy, not a
route: neighbouring nodes may ask for incompatible headings. Where several headings
are already nominal, the least-relief heading is not a preference.

Fractions are given two ways: of all valid nodes, and of the nodes where the map
supports the box. Unknown nodes are mostly a band along the map edge as wide as the
inflated box, so the second is the fairer comparison between vehicles.

## Verification

`clearance_geometry` (17 checks, no file input) covers the flat seabed, planes
against the closed form for both support rules, the critical slope, forward and
starboard offset boxes on a spike, a brute-force maximum on rough terrain, holes and
map edges, margin monotonicity, heading reversal, class thresholds and the heading
sweep on a mound and a ridge. `clearance_cases` reads the shipped envelopes and the
three example maps and compares node counts with the Python reference.

Cross-language check, 26 November 2026: the C++ tool and the independent Python
module (`offline_cpp/src/clearance_free_space.py`) were run on the three example
maps and the three measured common-grid maps, both boxes, margins 1.0/1.0, 1.0/0.5
and 0.5/0.5 m, ceilings 3.67 and 5.73 m, both support rules: 144 runs. Every heading
row, the best heading, the per-node classes and both class rasters agree node for
node; lift rasters agree within 1e-5 m (float32 storage). Run on Linux with GCC 13
and GDAL 3.8; not yet run on macOS.

Best single heading, 3.0 m standoff, 3.67 m ceiling, margins 1.0 m horizontal and
0.5 m vertical, bilinear support, percent of valid nodes:

| Map | Box | Heading | Nominal | Liftable | Unreachable | Unknown |
| --- | --- | --- | --- | --- | --- | --- |
| Case 1 example | ROV | 0 | 81.7 | 1.0 | 3.1 | 14.1 |
| Case 1 example | LASAUV | 0 | 85.3 | 0.7 | 2.2 | 11.8 |
| Case 2 example | ROV | 75 | 67.7 | 8.2 | 10.2 | 13.8 |
| Case 2 example | LASAUV | 75 | 78.3 | 7.2 | 2.6 | 11.8 |
| Case 3 example | ROV | 90 | 80.5 | 3.6 | 5.2 | 10.7 |
| Case 3 example | LASAUV | 0 | 86.4 | 1.8 | 3.2 | 8.5 |

The example maps are the simplified ones. On the measured maps the same settings
give less nominal area (ROV: 78.1, 55.4 and 71.2 percent), so the simplified maps
understate the clearance problem.

## Limits

- Level box: pitch and roll are not modelled. Exact for the ROV study model, a
  simplification for a pitching vehicle.
- One box for vehicle and payload. The shipped dimensions are provisional; the real
  assembly envelope and the sensor's vertical position in it are open questions.
- The sensor reference sits on DEM nodes. Poses between nodes, and the motion
  between poses, belong to the route stage.
- The margins are the only allowance for navigation and map error.

## Differences from the Python reference

Same model and the same counts. The C++ library separates the horizontal dilation
(`relief_under_box`) from the vertical thresholds, so sweeps over vertical margin,
standoff and range ceiling reuse one relief raster. Class codes start at 1 because
0 is raster nodata here; the Python module uses 0 to 3 and -1 for outside. An offset
box is swept over a full turn; the Python CLI always sweeps half a turn.
