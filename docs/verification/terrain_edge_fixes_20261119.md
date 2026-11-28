# Terrain edge cases: fixes and verification

The fixes affect terrain analysis and the straight-strip inventory. They do not
change the polygon-based closed global route generator or its mission rules.
The output manifest records the revised segmentation, cleanup, knoll and strip
algorithms. Configuration files did not need new thresholds.

## Behavior

- **SLIC:** a finite cell beyond every centroid's search window is retained for
  the normal four-connected grouping step rather than aborting the map. An
  isolated group cannot reuse another group's ID without a shared edge. Crop
  still happens afterwards, so pre-crop and post-crop labels remain available.
- **Knolls:** rank-deficient or unresolved bases cannot pass the elongation
  test. Descent continues: a broader base below a narrow crest may still qualify.
  A flat summit uses the supported summit cell nearest the centroid of its
  supported cells (row-major only for exact ties). A plateau with no supported
  summit is still recorded as outside analysis support.
- **Cleanup:** re-evaluate eligibility on the current pixels before absorption.
  Both the area floor and the planning-width/length checks apply to the union
  as it exists at that moment, not just to the original fragments.
- **Strip geometry:** project the full square cells, not just their centres.
  A cell of side `c` contributes `c * (abs(cos(heading)) + abs(sin(heading)))`
  to the projected span. Capacity and centred strip placement both reserve
  `margin_m` at the two sides of the cross-track extent. If there is no room,
  the piece remains in the inventory with zero lanes. This is not a local
  obstacle buffer or an along-track setback. Endpoints are still clipped to
  the actual footprint; concavities and holes can reduce usable lane count.

## Six-map comparison

The reference is the research archive `output/native_strips_knolls_20261119`.
Using the same inputs and profiles (including zero margin), all six reruns
retained the SLIC labels, final policy, planning pieces, surveyed strip
coordinates and knoll footprints. Piece-level feasibility did not change.

| Input | Planning pieces | Revised bounding-box lane estimates | Selected knolls |
| --- | ---: | ---: | ---: |
| Original Case 1 | 27 | 2 | 1 |
| Original Case 2 | 26 | 1 | 1 |
| Original Case 3 | 46 | 4 | 4 |
| Simplified Case 1 | 20 | 1 | 1 |
| Simplified Case 2 | 10 | 0 | 1 |
| Simplified Case 3 | 20 | 0 | 5 |

Each of the eight estimates increased by one. These are estimates, not eight
additional survey strips. One rejected flat summit (original Case 2, candidate
28) moved its representative; its rejection reason did not change.

CTest covers a disconnected DEM before and after crop, a collinear ridge with
and without a valid lower base, mirrored and unsupported plateaus, exact-fit
and impossible side margins, a rotated square, and live eligibility in each
merge pass. The historical Python implementations are not the acceptance
reference for the intentionally corrected edge cases.
