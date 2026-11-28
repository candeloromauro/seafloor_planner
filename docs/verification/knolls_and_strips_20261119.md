# Native endpoint and verification, 2026-11-19

This run predates the [terrain edge fixes](terrain_edge_fixes_20261119.md)
and the [graph merge correction](route_and_graph_fixes_20261119.md). Its table
documents the first native comparison, not the latest Case 3 region counts.

The two optional stages require cleaned planning regions. The study comparison
used the bundled segmentation reference config, cleanup config and illustrative
knoll profile, without a physical override. It is not a rerun of the paper's
closed-route mission configuration. Results below use 0.5 m pixels, 3 m global
strip spacing, class-dependent regional spacing, and the same cropped planning
support for both designs.

| Input | Knoll seeds / selected | Global / regional straight segments | Pieces below strip-size test / all |
|---|---:|---:|---:|
| Original boulder | 22 / 1 | 31 / 539 | 4 / 27 |
| Original canyon | 40 / 1 | 44 / 489 | 11 / 26 |
| Original vents | 69 / 4 | 32 / 758 | 14 / 46 |
| Simplified boulder | 7 / 1 | 31 / 417 | 3 / 20 |
| Simplified canyon | 4 / 1 | 44 / 317 | 4 / 10 |
| Simplified vents | 13 / 5 | 32 / 461 | 2 / 20 |

## What the outputs mean

- Prominence is peak elevation minus the window minimum; **height** is peak
  minus the lowest cell of the selected base. The core radius uses the farthest
  cell centre from the core centroid plus half a pixel (not a minimum enclosing
  circle of pixel corners). The optional buffer is not part of the measured
  feature. Ellipse fields use the reference's two-standard-deviation scales, not
  full axis diameters; orientation is modulo 180 degrees in the raster frame.
- Candidate IDs are row-major within this run, not persistent site identities.
  Prepared raw inputs can use context outside the AOI to avoid artificial maxima;
  no peak outside the AOI or base outside finite cropped support can be selected.
  Nodata neighbours are ignored in the maximum filter rather than left to
  SciPy's NaN-dependent filtering. This exposes two additional rejected seeds
  on each of the simplified canyon and vents. No selected seed changed on any
  of the six inputs. Only positive planning IDs vote for the owner.
- The JSON states radii and shape gates directly. The example's 4.5--12 m
  range corresponds to 9--24 m diameters; its 2.75 m buffer is provisional.
  Explicit settings are independent of the terrain-feature physical profile.
  A null prominence or descent limit uses the reference's map statistics; both
  resolved limits are saved in the manifest. Selection is not field validation.
- The strip-size test requires two distinct offsets each having a continuous
  segment of at least 5.5 m under this profile. Several short segments cannot
  be added together to qualify. A failed piece is retained; it might be served
  by changing heading, phase, spacing or ownership. A pass does not guarantee
  coverage, clearance or feasible turns. Neither design fills missing terrain.

## Checks and remaining work

The research-side scripts `scripts/verify_cpp_knolls.py` and
`scripts/verify_cpp_strips.py` take one or more native output directories.
They replay the Python detector with the same inputs and independently compare
line geometry against Shapely polygon intersections. The knoll check includes
selection/rejection, ownership, threshold values, measured cores and dilated
footprints. The strip check compares geometry and total length, containment
including holes, minimum-box orientation area, and usable lane counts.
Native tests cover plateau/nodata handling, separated peaks within one region,
base expansion, a clipped hole, east/north heading and distinct usable lanes.

The next conversion boundary is **complete connected planar routes**. Two
Python workflows exist: the exploratory coverage proxy and the manuscript's
closed Case 1 comparisons. Plain strip inventory is not interchangeable with
either full workflow. Preserve the manuscript inputs (gate, permitted maneuver
area, radius limit, target support and sensing rules) as comparison fixtures
before replacing its route generator. Spiral/radial feature tracks, connectors,
ordering, standoff and tilt references, the multibeam screen and mission-level
comparisons still require the research implementation. Python plotting and
verification are not native runtime dependencies. Do not retire those references
until the downstream route and product checks pass.
