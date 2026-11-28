# research: the Python that goes with the planner

The planner components are C++, one level up. This folder holds what is still
Python: experiment drivers, reference implementations and the frozen inputs they
read. It was created on 27 November 2026 so that the code used for Paper 1 sits in
one place. Everything here is a copy or a new file; nothing was moved or deleted at
the original locations.

## What is here

| Folder | Content | Runs from this folder alone? |
| --- | --- | --- |
| `t2_holes/` | New. Planned camera coverage of a prepared route: where does the plan leave holes? Driver, figure script, results of 27 November. | Yes |
| `t1_screen_check/` | New. Checks of the multibeam screen `t1_multibeam_screen`: reproduction, formulas against an independent plane model, station spacing, speed. Results of 27 November. | Yes, needs the built planner |
| `route_height/` | New. Python reference of the C++ `height` component (tool `route_height`), the comparison of the two on the Case 1 standard route, the grade sweep and the line profile figure. Results of 28 November. | Yes, needs `build_height/route_height` |
| `clearance_reference/` | Python reference of the C++ `clearance` component (module, 25 tests, margin sweep, note). | Yes |
| `data/case1_t2_uniform/` | Frozen inputs of the standard-route baseline on the measured Case 1 map: map, route, stations, clock, feature cells. `dem.tif` is band 1 of `screen_grid.tif` as a one-band file, which the C++ tools need. | Data only |
| `data/case1_t1_uniform/` | Frozen inputs of the multibeam baseline on the simplified Case 1 map: grid, acoustic model, stations at three spacings. | Data only |
| `data/dives/` | The two recorded-dive pictures supplied by Mauro on 27 November. | Data only |
| `missions/` | Study definitions (camera screen values, survey settings). Copy of `docs/missions`. | Data only |
| `scripts/` | Copy of `docs/scripts` from `~/Documents/ChatGPT sources/MBARI/docs`: mosaic study, speed study, Case 1 route studies. | Partly, see below |

## Run

From the planner root. Needs Python 3 with numpy, scipy, pandas, rasterio, affine,
matplotlib and pytest, a C++17 compiler reachable as `c++`, and for the multibeam
check the built planner (`build/acquisition/t1_multibeam_screen`, or `--tool`).

```sh
python3 research/t2_holes/score_holes.py --out research/t2_holes/my_run --link-sweep
python3 research/t2_holes/figure_case1_baseline.py research/t2_holes/my_run
python3 research/t1_screen_check/check_t1_screen.py --out research/t1_screen_check/my_run
python3 research/route_height/check_route_height.py --out research/route_height/my_run
python3 research/route_height/figure_profile.py research/route_height/my_run
(cd research/clearance_reference && python3 -m pytest -q)
```

`score_holes.py` refuses an output folder that exists and writes `summary.json` last.
It should reproduce `t2_holes/results_20261127/summary.json` exactly.
`check_route_height.py` needs the tool built first (`cmake -S height -B build_height`,
`cmake --build build_height`, see `docs/route_height.md`) and takes about a minute.

## What `scripts/` can and cannot do from here

The copy is complete and is the place to read the code and to import it:
`t2_holes/score_holes.py` imports the evaluator `scripts/mosaic_study/run.py`
unmodified. Three limits:

1. **Archived studies do not rerun from the copy.** Each prepared route stores the
   absolute path and hash of its inputs (`preparation.json`), and `run.py
   --route-study` checks them. Started from this folder it stops with a `KeyError` on
   the mission path. Archived studies rerun only from the original location.
2. **The result archives were not copied** (`docs/results`, 638 MB, mostly superseded
   experiments). Only the inputs of the one baseline in use are in `data/`.
3. **Eight scripts still need the Python prototype** at `~/python_projects/offline_cpp`
   (route preparation: `prepare_spacing.py`, `prepare_pivots.py`, `whole_map_study.py`,
   `regional_case1.py`, `original_case1.py`, `form_orbit_detour.py`, and two Case 1
   route scripts).

Rule for anything new: its own folder here, inputs from `data/` by relative path, a
new output folder per run, input hashes in the summary. `t2_holes/` is the pattern.

## What has been checked, and what has not

Checked:

- `clearance_reference` against the C++ component: 144 runs, identical counts
  (`docs/clearance_map.md`).
- The camera footprint model of the mosaic study: the archived score of the uniform
  route is reproduced bit for bit, the ground-sample-distance formula in
  `pinhole.cpp` agrees with the closed form, the flat-plane overlaps agree with the
  closed form, and the study's own tests pass.

- The multibeam screen `t1_multibeam_screen`: archived counts reproduced, formulas
  agree with an independent plane model, converged in station spacing. Its passing
  share has a cliff at 0.25 m/s, 25% above the nominal speed. See
  `t1_screen_check/results_20261127/README.md`.

- The C++ `height` component (`route_height`) against `route_height/reference.py`
  on the Case 1 standard route: every station agrees for five grade limits. Its clock
  for the route at nominal height is within 0.4% of the clock stored with the route.
  See `route_height/results_20261128/README.md`.

Found:

- The mosaic study's headline, "share of the area in one connected mosaic", must not
  be used. Its 60% cross-line link threshold equals the nominal overlap of the
  2 m line spacing it scores. See `t2_holes/results_20261127/README.md`.

- The standard route does not hold the sensor 3 m straight above the seabed. It
  tilts the sensor head with the slope along the line and holds 3 m along the tilted
  axis. On the survey lines the height above the seabed below is 3.00 m in the
  median, 2.98 to 3.19 m for nine stations in ten, 2.1 to 6.7 m at the extremes. The
  notes of 27 November say "3 m above the seabed"; read that as "3 m along the sensor
  axis". The effect on the clearance shares along the lines is under one point.

Not checked yet. Numbers from these do not go into the paper until they are:

- the Python that builds the multibeam poses (`prepare_simplified_t1.py`);
- the T3 view score;
- route generation and the sensor pitch at each station (`prepare_spacing.py`). The
  stored clock is reproduced within 0.4% by `route_height`, the code is not read yet;
- the credit boxes of `speed_study`, including its 3 m standoff gate.

Everything in this folder was run on Linux (Python 3.13, GCC 13). Nothing here has
been run on macOS yet.
