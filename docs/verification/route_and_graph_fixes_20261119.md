# Routing and initial graph merge: regression record

## Planner behavior

- A full turn of the survey heading produces the same strips. A half turn
  reverses the sweep axis: it preserves the zero-phase lane positions and
  reverses the side of a deliberately nonzero phase. At projected map
  coordinates, a tolerance on the width/spacing ratio prevents an exact fit
  gaining a lane through roundoff.
- The ordinary strip-order search is unchanged for missions it already solves.
  If it finds no closed tour and there are at most 12 strip fragments, the
  planner evaluates all directed connector pairs and checks every strip order
  and orientation by subset dynamic programming. This includes leaving and
  returning to the specified gate pose. The result is shortest **on that
  connector graph**, not among all geometrically possible vehicle paths.
  A failed larger search reports that feasibility is undetermined.
  The route JSON records which sequencing method succeeded.
- With zero via trials, no detour grid is built or searched. Direct connectors
  still have to pass the same curvature and containment checks.
- The initial graph merge now checks the current area of the source region
  before absorbing it. Reaching the minimum area protects it from another
  forced absorption in that pass. This does not forbid merging other
  undersized neighbors into it. The manifest identifies the merge revision.

## Reproduced cases

On a 20 by 10 m rectangle at 5 m spacing, 0, 180 and 360 degrees (zero phase)
each gave two strips and 40 m of survey travel. With detours disabled, changing
grid spacing from 12 m to 0.01 m left the total at 113.438953 m.

On the 25 by 18 m five-strip example, the default search used the fallback
and returned a 276.886908 m tour, matching independent exhaustive enumeration.
It had zero gate-position error, zero sampled length outside the permitted
maneuver area and a 2.010303 m minimum radius (required: 2 m).
The Case 1 reference still has 36 strips, 133 analytic pieces and a
2848.773715 m planar length. Neither test establishes vehicle feasibility in 3D.

## Effect on terrain outputs

All six maps were rerun against the previous terrain-edge-fix baseline.
Planning labels and straight-strip inventories were identical on all three
simplified maps and original Cases 1 and 2. On original Case 3:

| Metric | Previous | Corrected |
| --- | ---: | ---: |
| Planning regions | 45 | 46 |
| Edge-connected pieces | 46 | 49 |
| Regional straight-strip fragments | 758 | 768 |
| Global straight-strip fragments | 32 | 32 |
| Selected knolls | 4 | 4 |

157 of 48,260 supported cells (39.25 square meters) changed planning class;
the remaining label-ID differences are not a measure of class change.
All six maps retained their selected peaks and footprint cells. An independent
geometry check reproduced the global and regional straight-strip inventories
and verified containment in the owner polygons. Passing that check does not
mean every regional piece can fit the requested minimum number of usable lanes.
