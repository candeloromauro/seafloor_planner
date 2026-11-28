# Verification records

These are dated checks, not operating instructions. For commands and configuration
paths that work with the current project, use the [planner guide](../planner_guide.md)
and [parameter guide](../parameter_guide.md).

| What was checked? | Record | How to use it |
| --- | --- | --- |
| Preparation and initial segmentation | [Standalone migration, Nov 17](standalone_verification_20261117.md) | AOI masking, raster resampling, support and initial C++/Python agreement; stops before regional cleanup. |
| Region cleanup | [Six-map cleanup review, Nov 17](cleanup_review_20261117.md) | Distinguishes terrain regions, planning regions and connected pieces. Its original counts predate later fixes. |
| Candidate knolls and unconnected strips | [Knoll and strip checks, Nov 19](knolls_and_strips_20261119.md) | Explains core vs. buffered footprint and actual uninterrupted lane lengths. |
| Edge cases | [Terrain corrections, Nov 19](terrain_edge_fixes_20261119.md) | Support, plateau selection, elongation, margins, projected dimensions and stale eligibility. |
| Complete uniform route | [Case 1 closed route, Nov 19](closed_global_route_20261119.md) | Gate, heading conventions, connections, length and limits of planar validation. |
| Route search and updated region counts | [Routing and graph regression, Nov 19](route_and_graph_fixes_20261119.md) | Equivalent headings, feasible small tours, detour settings and the revised Case 3 partition. Use this update when comparing Case 3 counts. |

The [research index](../related_work.md) links the original stage-2 segmentation
report, its corrected curvature comparison and the independent audit fixtures.
