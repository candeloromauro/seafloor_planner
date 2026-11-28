# Route height: how high must the sensor fly along a route?

`route_height` takes a prepared route (stations with position, heading and sensor
pitch) and the prior DEM, and answers: **what is the lowest height of the sensor
along this route that gives the nominal standoff where it can, keeps the margins of
the vehicle box everywhere the map can tell, and never climbs or descends more
steeply than a stated limit? And how long does the route then take?**

It is the route stage that `clearance_map` leaves open: poses between DEM nodes,
any heading at any station, and the motion from one station to the next.

## Model

At station `i` two things bound the height of the sensor reference from below.

```
nominal_i = z(p_i + s0 sin(pitch_i) t_i) + s0 cos(pitch_i)
floor_i   = highest_i + b + m_v
```

- `nominal_i` is the height the mapping product asks for: range `s0` from the seabed
  along the pitched sensor axis (`t_i` is the horizontal unit vector of the heading).
  With zero pitch it is the seabed below the sensor plus `s0`. This is the rule the
  Python route studies use for their poses, so the two agree station by station.
- `highest_i` is the highest DEM node among all bilinear patches touched by the
  vehicle box at the station pose, the box inflated by the horizontal margin `m_h`
  and by the allowance below. `b` is how far the box bottom lies below the sensor
  reference and `m_v` the vertical margin, as in `clearance_map`. At a DEM node, with
  no allowance, `highest_i` is exactly the DEM plus the relief of `clearance_map`.

The planned height is the lowest profile at or above both with grade at most `g`:

```
height_i = max over j of [ max(nominal_j, floor_j) - g |s_i - s_j| ]
```

It is the least element of the admissible set: any profile that respects both bounds
and the grade limit is at or above it at every station. One forward and one backward
pass over the stations compute it exactly. Stations at one position (a turn on the
spot) get one common height, high enough for every heading of the turn.

**Between stations.** Position, heading and height are taken to vary linearly from
one station to the next. A point of the box then moves by at most
`d = |dp| + R |dheading|` over a step, `R` being the largest distance of a box point
from the sensor reference. The box at each station is inflated by the larger `d` of
its two steps (the *allowance*). The box at any pose within a step then lies inside
the inflated boxes of both end stations, so a height that meets the floors at the
stations keeps the margins in between as well. For the Case 1 standard route the
allowance is 0.125 m on the lines and 0.131 m in the turns.

**Where the map cannot tell.** If the map does not support the whole inflated box,
the floor is unknown and only the nominal height is planned; the station is reported
as `unknown`, never as clear. Where there is no nominal height either (off the map),
the height is the straight line between the neighbouring stations that have one.

Each station gets a state and the bound that fixes its height:

| State | Meaning |
| --- | --- |
| `nominal` | planned height is the nominal height |
| `lifted` | above nominal by no more than `max_range - s0` |
| `beyond_range` | above nominal by more than that |
| `unknown` | the map does not support the whole inflated box |
| `no_pose` | the seabed the sensor refers to is off the map |

| Binding | The height is fixed by |
| --- | --- |
| `standoff` | the nominal height at this station |
| `clearance` | the floor at this station |
| `grade` | a floor or nominal height elsewhere, through the grade limit |
| `none` | nothing known here |

`lifted` against `beyond_range` compares the lift with the range headroom. It is an
indicator for the route table. Whether an image or a sounding is still usable is
decided by the product evaluators, from the actual poses.

## Time

`time_route` gives the minimum time along the stations for a height profile. On a
step that changes position the horizontal speed `v` is limited by

```
v sqrt(1 + grade^2) <= planned speed      v |grade|       <= vertical speed limit
v |dheading/ds|     <= yaw rate           v |dpitch/ds|   <= pitch rate
```

and changes by at most the acceleration limit. The first line makes the planned
speed a speed along the path, height change included, which is what sets the spacing
of pings and frames on a slope the vehicle follows. Consecutive stations at one
position are a stop: yaw and pitch turn from rest to rest, one after the other. The
route starts and ends at rest. Each step is timed in closed form (speed up, hold,
slow down), so the result does not depend on how finely a straight line is sampled.

The tool reports three clocks: the planned height, the same route at its nominal
height, and the route with no height change at all.

## Build and run

Like `clearance`, the component joins the planner build once the root
`CMakeLists.txt` has `add_subdirectory(clearance)` and `add_subdirectory(height)`
after `add_subdirectory(terrain)`. Until then, from the project root:

```sh
cmake -S height -B build_height -DCMAKE_BUILD_TYPE=Release
cmake --build build_height -j
ctest --test-dir build_height

./build_height/route_height \
  --dem research/data/case1_t2_uniform/dem.tif \
  --stations research/data/case1_t2_uniform/stations.csv \
  --envelope config/shared/equipment/geometry/rov_assembly_box.json \
  --margin-horizontal 1.0 --margin-vertical 0.5 \
  --standoff 3.0 --max-range 3.67 --max-grade 1.0 \
  --speed 0.2 --acceleration 0.05 --max-vertical-speed 0.2 \
  --yaw-rate 10 --yaw-acceleration 5 --pitch-rate 2 --pitch-acceleration 1 \
  --output output/route_height_case1
```

- **DEM:** north-up, square pixels, projected metre CRS, one band.
  `research/data/case1_t2_uniform/dem.tif` is band 1 of `screen_grid.tif`.
- **Stations:** comma-separated with a header. Needs `s_m`, `east_m`, `north_m`,
  `heading_rad` (radians counterclockwise from grid East); `pitch_rad` and `kind` are
  optional. Use closely spaced stations: the allowance is the station step.
- **Every number is explicit.** Nothing is taken silently from the equipment
  inventory. The values above are the provisional ones of `rov_lass.json`.
- `--max-grade` is metres of height per metre along the route. At 1.0 and the
  planned speed of 0.2 m/s the vertical speed stays below 0.2 m/s.
- The output directory must not exist. `summary.json` is written last.

## Outputs

| File | Content |
| --- | --- |
| `stations_height.csv` | one row per station: the input columns, `seabed_m`, `nominal_m`, `highest_m`, `floor_m`, `height_m`, `lift_m`, `state`, `binding`, `allowance_m`, `speed_mps`, `time_s` |
| `summary.json` | settings, file hashes, route length by state for the whole route and per `kind`, the route at its nominal height (length that breaks the margins, deepest breach), the three clocks |

## Verification

`height_geometry` (12 groups, no file input): the bilinear surface of a plane; the
nominal height with pitch on a slope; the pose query against the raster of
`clearance_map` at every node for six headings and two boxes, bit for bit; the pose
query as an upper bound of the surface under the box at random poses; the allowance
on lines, turns and heading wrap; the statement about the motion between stations,
by sampling the box at poses inside random steps; the two passes against the
definition evaluated directly; a route onto a 5 m plateau against its closed form;
the clock against closed forms (level line, short line, slope, slow zone, stop and
turn, tilt), each at several sampling densities; input checks; the station reader.

Cross-language check, 28 November 2026 (`research/route_height`): the tool was run on
the Case 1 standard route (41,626 stations, 4,729 m) for five grade limits, and every
column recomputed by an independent Python reference that uses a second method where
one exists (the evaluator's own surface sampler, a patch-based box test, the
definition of the profile evaluated over all station pairs, a clock integrated in
5 mm pieces). Heights, floors and allowances agree within the six printed decimals,
states and bindings agree at every station, arrival times within 0.25 s of 26,000 s.
Run on Linux with GCC 13 and Clang 18, address and undefined-behaviour checks clean;
not yet run on macOS.

## Case 1 standard route

Measured Case 1 map, 41 lines 2 m apart heading East and West, provisional ROV box
(4.0 x 2.5 x 3.0 m, bottom 0.5 m below the sensor reference), margins 1.0 m and 0.5 m,
standoff 3 m, camera range 3.67 m, speed 0.2 m/s. Lengths are along the 4,321 m of
survey lines.

Flown as planned, at its nominal height, the route breaks the margins on 308 m of
the lines (7.1%), by up to 7.1 m. On 200 m (4.6%) the seabed within the horizontal
margin of the box is as high as the bottom of the box.

| Grade limit | At nominal height | Lifted, in range | Beyond range | Largest lift | Time | Against the nominal-height clock |
| --- | --- | --- | --- | --- | --- | --- |
| 0.25 | 2288 m (52.9%) | 734 m (17.0%) | 657 m (15.2%) | 7.97 m | 25,204 s | -2.5% |
| 0.5 | 2969 m (68.7%) | 349 m (8.1%) | 360 m (8.3%) | 7.12 m | 25,448 s | -1.6% |
| 1 | 3273 m (75.7%) | 186 m (4.3%) | 220 m (5.1%) | 7.12 m | 25,742 s | -0.5% |
| 2 | 3351 m (77.5%) | 142 m (3.3%) | 186 m (4.3%) | 7.12 m | 26,066 s | +0.8% |
| 4 | 3366 m (77.9%) | 134 m (3.1%) | 178 m (4.1%) | 7.12 m | 26,301 s | +1.7% |

In every row 585 m (13.5%) is `unknown`, the band along the map edge as wide as the
inflated box, and 57 m (1.3%) has no pose. The nominal-height clock is 25,861 s; the
clock stored with the route by the earlier Python studies is 25,750 s (0.4% less,
from code that has not been audited).

Reading: keeping the margins costs almost no time on this route. It costs coverage:
about 180 m of line cannot be flown within camera range at this heading and line
position however steep the climb allowed, and a gentler climb limit lengthens that.
What these lifts do to the images and soundings is the next step, with the product
evaluators run on the planned heights.

## Limits

- Level box, one box for vehicle and payload, provisional dimensions. The height of
  the sensor in the assembly decides `b`, and every floor moves with it.
- The map is taken as known before the dive. Terrain the DEM lacks is not seen.
- Motion between stations is linear in position, heading and height. No navigation
  error beyond the margins, no current, no tether.
- The profile has corners, and vertical acceleration is not limited. A profile with
  bounded vertical acceleration `a` that stays above this one exists within
  `(g v)^2 / a` of it (sup-convolution then closing with a parabola), 0.8 m for
  `g = 1`, `v = 0.2 m/s`, `a = 0.05 m/s2` and 0.2 m for `g = 0.5`. That bound is
  derived, not implemented or tested.
- The pitch at each station is an input. The pitch values of the Case 1 route come
  from the earlier Python route preparation, which has not been audited.
- Yaw and pitch accelerations are applied at stops only.
