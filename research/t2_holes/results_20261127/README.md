# Case 1 standard route: audit of the mosaic score and planned holes (27 November 2026)

Route scored: the archived uniform route on the measured Case 1 map
(`data/case1_t2_uniform`): 41 lines 2 m apart, heading East, 4325 m of survey lines,
camera 3 m above the seabed, 11331 exposures. Camera and vehicle-box values are the
provisional study values.

Reproduce with

```sh
python3 research/t2_holes/score_holes.py --out research/t2_holes/my_run --link-sweep
python3 research/t2_holes/figure_case1_baseline.py research/t2_holes/my_run
```

Note added 28 November. "Camera 3 m above the seabed" in this note is not exact. The
route tilts the sensor head with the slope along the line and holds 3 m along the
tilted axis. On the survey lines the height above the seabed below is 3.00 m in the
median, 2.98 to 3.19 m for nine stations in ten, and 2.1 to 6.7 m at the extremes.
The hole areas of the first column use the real poses and are not affected. The
clearance classes along the lines, and with them the "keeps its margins" column,
assume a vertical 3 m. With the real pose heights the share clear at standoff is
78.8% instead of 78.0%, and the share that must rise 6.9% instead of 7.6%, so that
column is slightly pessimistic. `route_height` (28 November) uses the real poses.

## 1. Was there an error in the evaluation?

No arithmetic error was found in the footprint model. The archived score is
reproduced exactly (0.20207627854475993 of the area in one mosaic; 1480 components,
8096 along-line links, 3075 cross-line links).

The error is in the criterion. Two images on different lines are linked when their
shared usable surface is at least 60% of the larger footprint. At 3 m the footprint is
5.27 m across, so lines 2 m apart overlap by 62.1% when the triggers line up, 58.5%
when they are half a frame apart, 60.3% on average. The threshold sits on the nominal
value, and the score measures which side of it each pair falls on:

| Cross-line threshold | Area in one mosaic (along-line 0.8) | (along-line 0.5) |
| --- | --- | --- |
| 0.20 | 96.0% | 96.3% |
| 0.40 | 85.8% | 95.9% |
| 0.50 | 77.6% | 95.7% |
| 0.55 | 74.6% | 95.4% |
| 0.58 | 69.9% | 93.8% |
| **0.60** | **20.2%** | **22.2%** |
| 0.62 | 16.8% | 20.5% |
| 0.65 | 8.8% | 11.4% |

Per frame, the best overlap with any frame of another line has median 0.591 and
quartiles 0.501 and 0.613. A camera 16 cm lower than 3 m takes the aligned overlap to
exactly 60%. The archived note `case1_t2_uniform_2m/README.md` in the original
results tree already recorded 87.3 / 19.7 / 7.5% at 55 / 60 / 65% for its route and
asked to test it against real image matches.

Consequence: every conclusion that rests on "area in one mosaic" is unreliable,
including the gains reported for regional headings. Whether real images at about 60%
sidelap match is an empirical question for real data, not something this model can
answer.

## 2. What the standard plan leaves uncovered

Usable image: in range, not hidden, sharp, and at least 3 pixels on 1 cm. Area
8637.75 m², of which 110.6 m² has no supported surface in the map and is excluded.
Percentages are of the whole area.

| | ROV held 3 m everywhere | ROV keeps its margins |
| --- | --- | --- |
| Holes on mapped seabed | 74.7 m², 0.87% | 221.4 m², 2.56% |
| Fewer than two images | 99.7 m², 1.15% | 260.0 m², 3.01% |
| Boulder core (145 m²) without an image | 22.5% | 55.1% |
| Terrain steeper than 45° without an image | 18.9% | 47.3% |
| Terrain below 15° (75% of the map) without an image | 0.01% | 0.44% |

- **Held 3 m everywhere** is what the study assumes: the camera is placed exactly 3 m
  above the seabed, also where the vehicle box cannot keep its margins. Optimistic.
- **Keeps its margins** drops the 581 exposures at poses where the box (margins 1.0 m
  horizontal, 0.5 m vertical) would have to rise above the 3.67 m camera range
  ceiling. It is a first-order estimate: the footprints of the remaining exposures
  are not recomputed for the lifted camera. Dropping every exposure that needs any
  rise gives 3.76% and 61.9% on the boulder core.
- 94% of the holes at 3 m are "insufficient detail": the surface is seen, too
  obliquely or from too far for 3 pixels on 1 cm. Occlusion is 1.4 m².
- At 3 m there are 217 hole pieces, the largest 19.2 m², 12 larger than 1 m².

Along the planned lines the box is clear at 3 m on 78.0% of the length, must rise with
the camera still usable on 3.2%, must rise beyond the camera range on 4.4%, and the
map cannot tell on 13.8% (edge band as wide as the inflated box); 0.6% is outside the
map. The largest rise is 7.0 m.

## 3. Limits

- One map, one route, one trigger phase. The camera values are provisional.
- A hindcast: the measured map is assumed known before the dive. Whether a map that
  showed the boulder existed before the recorded dive is not established.
- The clearance screen is static and per pose, with a level box (see
  `docs/clearance_map.md`).
- Holes are counted on the 0.5 m prior map resampled to 0.125 m patches. Relief
  smaller than the map resolution is invisible to this count.

## Files

| File | Content |
| --- | --- |
| `summary.json` | all numbers above, settings and input hashes |
| `holes.tif` | 0.125 m rasters: usable images as planned, usable images with margins kept, hole class, feature core |
| `clearance_classes_route_heading.tif` | clearance class of the box at the route heading (Python reference codes) |
| `case1_baseline.png` | recorded dive, standard plan, clearance, holes |
