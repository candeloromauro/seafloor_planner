# Case 1 standard route: sensor height that keeps the margins (28 November 2026)

Tool: `route_height` (C++ component `height`, guide in `docs/route_height.md`).
Route: the archived uniform route on the measured Case 1 map (`data/case1_t2_uniform`),
41,626 stations, 4,729 m, of which 4,321 m are survey lines. Box, margins, camera
range and vehicle limits are the provisional study values. Computed on Linux (GCC 13,
Python 3.13); nothing here has been run on macOS yet, and the paths inside the JSON
files are those of that run.

Reproduce, from the planner root, after building the tool (`docs/route_height.md`):

```sh
python3 research/route_height/check_route_height.py --out research/route_height/my_run
python3 research/route_height/figure_profile.py research/route_height/my_run
```

## 1. Does the C++ agree with an independent calculation?

Yes. For each of five grade limits every column of the station table was recomputed
by `reference.py`, which uses a second method wherever one exists.

| Quantity | C++ | Python reference | Largest difference |
| --- | --- | --- | --- |
| Seabed and nominal height | own bilinear sampler | the evaluator's sampler (`run.py`) | 5e-7 m (print rounding) |
| Highest node under the box | nodes against a padded box | patches against the box | 5e-7 m, same unknown stations |
| Planned height | two passes | definition over all station pairs | 5e-7 m |
| State and binding | | | 0 of 41,626 stations differ |
| Arrival time | closed form per step | integrated in 5 mm pieces | 0.25 s of 26,000 s |

## 2. The standard plan at its nominal height

Along the survey lines the plan breaks the margins (1.0 m horizontal, 0.5 m vertical)
on 308 m (7.1%), by up to 7.1 m. On 200 m (4.6%) the seabed within the horizontal
margin is as high as the bottom of the vehicle box. On 585 m (13.5%) the map cannot
tell (edge band), and 57 m (1.3%) has no pose.

These lengths include the allowance for the motion between stations (0.125 m). The
per-node screen of 27 November gave 7.6% needing a rise; the two are not the same
count (stations and their real poses here, nearest node and a vertical 3 m there).

## 3. What the grade limit trades

| Grade limit | At nominal height | Lifted, in range | Beyond range | Largest lift | Time | Against the nominal-height clock |
| --- | --- | --- | --- | --- | --- | --- |
| 0.25 | 2288 m (52.9%) | 734 m (17.0%) | 657 m (15.2%) | 7.97 m | 25,204 s | -2.5% |
| 0.5 | 2969 m (68.7%) | 349 m (8.1%) | 360 m (8.3%) | 7.12 m | 25,448 s | -1.6% |
| 1 | 3273 m (75.7%) | 186 m (4.3%) | 220 m (5.1%) | 7.12 m | 25,742 s | -0.5% |
| 2 | 3351 m (77.5%) | 142 m (3.3%) | 186 m (4.3%) | 7.12 m | 26,066 s | +0.8% |
| 4 | 3366 m (77.9%) | 134 m (3.1%) | 178 m (4.1%) | 7.12 m | 26,301 s | +1.7% |

Clocks: nominal height 25,861 s, no height change 24,890 s, stored with the route by
the earlier studies 25,750 s. A gentle limit is faster than the nominal-height clock
because terrain following at exactly 3 m has steep steps of its own, which the
vertical speed limit of 0.2 m/s slows down.

- Keeping the margins costs almost no time on this route (within 2% for limits from
  0.5 to 4).
- It costs height over the features. About 180 m of line cannot be flown within
  camera range at this heading and line position, however steep the climb allowed.
- Between a limit of 1 and 4 little changes; below 1 the lifted length grows fast.

`line_profile.png` shows the line at northing 4030435, which passes beside the top
of the boulder. Below the sensor the seabed peaks at -1213.3 m. Under the inflated
box (4.75 m wide with margins and allowance) the highest seabed is -1207.0 m, 6.3 m
higher, and that is what sets the floor.

## 4. Limits

- Not yet a statement about holes or soundings: the product evaluators have not been
  run on these heights. "Beyond range" compares the lift with 0.67 m of headroom.
- A hindcast on the measured map, one route, provisional box. The sensor is assumed
  0.5 m above the bottom of the box; every floor moves with that number.
- Corners in the profile, no limit on vertical acceleration (see the guide).
- The pitch at each station comes from the earlier route preparation, not audited.

## Files

| File | Content |
| --- | --- |
| `summary.json` | agreement, the tables above, settings, input hashes |
| `grade_G/stations_height.csv` | station table of the tool for grade limit G |
| `grade_G/summary.json` | summary of the tool for grade limit G |
| `line_profile.png` | profile of one line across the boulder, grade limit 1 |
