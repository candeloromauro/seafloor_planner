# Clearance free space and product feasibility

Step 1 of the clearance-first planner. Given a prepared DEM, a vehicle box and
margins, compute where a level vehicle can hold the nominal standoff, where it
must climb, and where no overhead pose can deliver the product. Nothing here
generates or edits a route.

Code: `src/clearance_free_space.py`. Tests: `tests/test_clearance_free_space.py`.
Sweep driver: `scripts/clearance_margin_sweep.py`.

## Definition

For sensor-reference position (x, y), heading psi, box half-length a0 and
half-width c0, box bottom b below the sensor reference, and margins m_h, m_v:

    floor(x, y, psi) = max over u in R_psi of z((x, y) + u) + b + m_v

R_psi is the rectangle with half-sides a0 + m_h and c0 + m_h, rotated to psi
and shifted by the box-centre offset. The pose keeps the margin if and only if
the sensor reference is at or above the floor. The floor is defined only where
the whole inflated box lies over supported DEM cells; elsewhere it is unknown.

    lift = max(0, floor - (z + nominal standoff))

Classes for a product whose quality limits allow a vertical range up to r_max:

| Code | Class | Condition |
|---:|---|---|
| 0 | nominal | lift = 0 |
| 1 | liftable | 0 < lift <= r_max - standoff |
| 2 | unreachable_overhead | lift > r_max - standoff |
| 3 | unknown | the DEM does not support the whole box |
| -1 | outside | not a valid DEM cell |

On a plane of slope alpha whose upslope direction makes angle delta with the
heading, the nominal standoff s0 is clear if and only if

    tan(alpha) <= (s0 - b - m_v) / (a |cos delta| + c |sin delta|)

`critical_slope()` returns this limit and the tests check the raster result
against it.

## Conventions

- Rasters are north-up with square cells in a projected metric CRS.
- Heading is counterclockwise from grid East, the native planner axis.
  Panel bearing (clockwise from North) = 90 - heading.
- `--support bilinear` (default) takes every node of each bilinear patch the
  box touches, so the floor bounds the interpolated surface from above.
  `--support nodal` uses nodes inside the rectangle only. The difference is a
  direct measure of how much the DEM resolution limits the answer.
- Standoff is vertical and the body is level. Sled tilt and body pitch or roll
  are not modelled here.

## Run

    ./bin/python -m pytest tests/test_clearance_free_space.py -q

    ./bin/python -m src.clearance_free_space \
        --dem output/simplified_bathymetry/Case1/original_common_grid.tif \
        --envelope config/equipment/geometry/rov_assembly_box.json \
        --margin-horizontal 1.0 --margin-vertical 0.5 \
        --standoff 3.0 --max-range 3.67 \
        --output output/clearance_free_space/case1_rov

Choose a new output directory. It receives `summary.json`, the lift raster and
the class raster at the best single heading, and the class raster for the
per-cell best heading. `--max-range 3.67` is the T2 ceiling for a 1 cm feature
at 3 pixels with 2.724 mm/pixel at 3 m; 5.73 is the nadir T1 ceiling for the
0.10/0.05 m footprint limits with a 1 x 0.5 degree beam (optimistic off nadir).

## First results, 26 November 2026

Measured DEMs on the common 0.5 m grid, 3 m standoff, T2 ceiling 3.67 m, best
single heading, bilinear support, fractions of valid AOI cells. Full table:
`output/clearance_free_space/margin_sweep_20261126.csv`.

| DEM | Vehicle box | Margins h/v (m) | Nominal | Liftable | Unreachable overhead | Unknown |
|---|---|---|---:|---:|---:|---:|
| Case 1 | ROV study box | 1.0 / 1.0 | 71.9% | 7.3% | 6.4% | 14.5% |
| Case 1 | ROV study box | 1.0 / 0.5 | 78.1% | 3.3% | 4.2% | 14.5% |
| Case 1 | LASAUV box | 1.0 / 1.0 | 80.3% | 3.9% | 4.0% | 11.8% |
| Case 2 | ROV study box | 1.0 / 1.0 | 45.7% | 12.4% | 28.4% | 13.6% |
| Case 2 | ROV study box | 1.0 / 0.5 | 55.4% | 10.2% | 20.6% | 13.8% |
| Case 2 | LASAUV box | 1.0 / 1.0 | 57.8% | 11.9% | 18.4% | 11.8% |
| Case 3 | ROV study box | 1.0 / 1.0 | 58.3% | 16.0% | 14.6% | 11.2% |
| Case 3 | ROV study box | 1.0 / 0.5 | 71.2% | 9.0% | 8.4% | 11.4% |
| Case 3 | LASAUV box | 1.0 / 1.0 | 72.7% | 10.7% | 7.6% | 9.0% |

With nodal support, Case 1 ROV at 1.0 / 1.0 gives 78.2% nominal, 4.7%
unreachable and 12.1% unknown. The 6-point gap between the two supports is the
resolution sensitivity of this screen on a 0.5 m grid.

## Limits

Static poses on the prior DEM. No swept volume, navigation or tracking error,
sled tilt, off-nadir observation, or terrain absent from the DEM. The screen is
a necessary condition for a route and an estimate of what overhead acquisition
can reach, not a clearance certificate. The equipment boxes are provisional.
