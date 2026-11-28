# Multibeam (T1) screen: checks of 27 November 2026

Tool checked: the planner's `t1_multibeam_screen` (`acquisition/`), on the archived
uniform route over the simplified Case 1 map (`data/case1_t1_uniform`): 36 lines 4 m
apart, heading 120 degrees, 2849 m including turns, sonar 3 m from the seabed along
its central ray, 0.20 m/s, 5 pings per second, 1024 beams over 170 degrees. A bin
passes when one sounding in it meets all limits at once: footprint axes at most
10 cm and 5 cm, sample spacing at most 5 cm along and across, range 1 to 10 m.

Reproduce with (about 3 minutes)

```sh
python3 research/t1_screen_check/check_t1_screen.py --out research/t1_screen_check/my_run
```

## Verdict

The screen computes what it says it computes, and the nominal setting does not sit on
a threshold the way the mosaic score did. Three caveats decide how its numbers may be
used in the paper; they are in section 5.

## 1. Reproduction

Built on Linux (GCC 13) from the unchanged sources. Same counts as the archive at all
three station spacings; best scores agree to 5e-13.

| Station spacing | Passing | Failing | Unknown | Passing share |
| --- | --- | --- | --- | --- |
| 0.5 m | 33181 | 1240 | 130 | 96.03% |
| 0.25 m | 33588 | 879 | 84 | 97.21% |
| 0.125 m | 33768 | 727 | 56 | 97.73% |

## 2. Formulas

Footprint axes, along and across spacing, incidence and range were compared with an
independent model on four planes: flat and level; flat with yaw and pitch; a cross
slope with yaw and pitch rates; a steep face. The independent model uses ray-plane
intersection and finite differences, none of the tool's projection formulas. Same
scored bins and same passing bins in all four; largest difference in any quantity
9e-8, which is the finite-difference error.

## 3. Station spacing

Stations are a numerical sampling of the route, not pings. Interpolating the archived
0.125 m poses down to the real ping spacing changes little:

| Station spacing | Passing share |
| --- | --- |
| 0.125 m (archived) | 97.73% |
| 0.0625 m | 97.83% |
| 0.04 m (the ping spacing at 0.20 m/s) | 97.88% |
| 0.02 m | 97.93% |

The archived 0.125 m result is within 0.2 points of converged. Results at 0.5 m
stations are 1.8 points low and should not be compared across routes.

## 4. Speed: where the cliff is

Along-track spacing on flat seabed is speed divided by ping rate: 4 cm at 0.20 m/s
and 5 Hz, against a 5 cm limit.

| Speed | Ping spacing / limit | Passing share |
| --- | --- | --- |
| 0.15 m/s | 0.60 | 99.2% |
| 0.20 m/s (nominal) | 0.80 | 97.7% |
| 0.22 m/s | 0.88 | 97.3% |
| 0.24 m/s | 0.96 | 94.0% |
| 0.25 m/s | 1.00 | 78.3% |
| 0.255 m/s | 1.02 | 32.1% |
| 0.30 m/s | 1.20 | 6.9% |

The nominal speed is at 80% of the limit, on the flat part of the curve. The cliff is
at 0.25 m/s.

## 5. What this means for the paper

1. **A speed pass must keep a margin.** A time-optimal speed profile pushes the speed
   to the spacing limit, which is exactly where the passing share falls from 94% to
   32% within 0.015 m/s. Plan to a stated fraction of the limit, and report the
   sensitivity.
2. **The failures depend on two assumed numbers.** At 0.20 m/s, 327 of the 727 failing
   bins are limited by along-track spacing and 384 by the 5 cm footprint axis
   (archived `gate_counts.csv`). Both follow from the assumed 5 Hz ping rate and
   0.5 degree beam. Confirm them with the vehicle team before any multibeam number is
   a headline.
3. **The credit rule is coarse, and the baseline differs from the camera's.** One
   passing sounding credits a whole 0.5 m bin, so the number is "bins with no
   acceptable sounding", not coverage at 5 cm. The camera holes are counted on
   0.125 m patches, on a different route (41 lines 2 m apart, heading East) and a
   different map (measured, not simplified). The paper needs one baseline route,
   scored for both sensors on the measured map at the same patch size. That needs a
   finer binning option in the tool and belongs to Step 2.

Also true of this baseline, as of the camera one: the sonar is placed exactly 3 m from
the seabed whether or not the vehicle box keeps its margins there, and 23.6% of the
route stations (turns outside the supported map) are not evaluated.

## Not checked

- The Python that builds the poses (`scripts/prepare_simplified_t1.py`: pitch
  schedule, heights, eligibility). Step 2 replaces it.
- The credit boxes of `scripts/speed_study`, where the 3 m plus or minus 0.3 m
  standoff gate lives. That gate is to be removed anyway.
- The T3 view score.
