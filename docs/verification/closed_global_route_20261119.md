# Closed uniform route: Case 1

This is the comparison route for the Case 1 boundary study. It starts and ends at
the same point and heading and drives every clipped survey strip once. Its inputs
are the mission polygon and configuration, **not** the archived route, DEM, or
terrain labels. No Python, saved sequence, or precomputed connectors are needed.

## Generating and interpreting a route

Run the uniform-route command in the [planner guide](../planner_guide.md#build-and-first-run). Relative polygon paths resolve against the
configuration file. Coordinates in the output are projected east/north metres.
The gate heading is clockwise from north; the sweep angle is counterclockwise
from east. The Case 1 gate is (562745, 4030415), due north, in EPSG:32610.
The example reuses the study's selected heading (120 degrees), spacing
(4.002640378964503 m) and zero phase; this program does not optimize those inputs.

1. Clip parallel lines to the original target with no setback. A notch or hole
   can create multiple survey fragments; the line does not bridge the missing area.
2. Evaluate directed links between strip endpoints using straight and mirrored
   Fermat pieces. A biarc or Dubins word supplies the geometry to fit; it is
   not executed as circular arcs. Check curvature analytically. Check the whole
   sampled polyline against the maneuver polygon with an inward guard.
3. Sequence strips using feasible connection lengths, including departure from
   and return to the gate. Try alternate orders and directions. This is a bounded
   search (at most 250 fragments), not proof of a globally shortest route.
   Reject an incomplete tour; do not fill a failed connection with a straight line.
4. Write each curve and its role in travel order. The roles are departure
   (`transfer`), acquisition (`survey`), between-strip connection (`turn`) and
   return. Only survey strips count as survey distance in the table below.

The 10 m buffer permits turns outside the science target, not acquisition there.
A positive polygon buffer can also shrink or close polygon holes for **transit**.
An exclusion that must remain forbidden for transit needs a separate keep-out
mask; this baseline does not model such obstacles. Nor does it check vehicle
dimensions, clearance, standoff, speed, sensor pose or multibeam quality.

## Verification

| Case 1 measure | Native result |
| --- | ---: |
| Survey strips / analytic pieces | 36 / 133 |
| Survey distance | 2,157.735 m |
| Departure / between-strip connections / return | 34.851 / 631.813 / 24.374 m |
| Total planar length | 2,848.774 m |
| Distance outside the science target (sampled polyline) | 644.161 m |
| Distance outside the permitted maneuver area | 0 m |
| Minimum horizontal turning radius | 2.000 m |

`closed_global_case1` regenerates the route and checks the ordered curve roles,
types, endpoints, Fermat parameters, length totals, and planar checks against a
test-only extract of the archived Python boundary-study result. Its SHA-256
before extraction was `757029af24a87d51952dce7a5a26ef586791f5b3a50105dbc8d94d19e917ec2b`.
`routing_geometry` independently tests mirrored turns and length, a hole that
splits survey lines, and refusal to use a rejected connector. These tests
establish translation fidelity for this case, **not** survey quality.

Small changes to polygon coordinates or floating-point tie breaking can produce a
different feasible sequence. The bundled AOI preserves the archived coordinates;
do not round them when repeating this specific comparison. For a different map,
judge feasibility and total acquisition/transfer costs, not identical strip order.
