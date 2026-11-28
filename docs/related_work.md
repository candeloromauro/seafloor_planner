# Related research and MB-System integration

These links are for the local research workspace: they assume the standalone
project is under `cpp_projects`, with `python_projects/offline_cpp` and the
MBARI workspace alongside it in their usual locations. The linked files are
maintained with their code, data or manuscript; none is needed to run C++.

## Scientific question, tasks and data

- [Journal manuscript](journal_manuscript/main.tex) and [manuscript build notes](journal_manuscript/README.txt).
- [LASS task specification](../../../Documents/ChatGPT%20sources/MBARI/docs/lass_task_specification_v0_1.tex): mapping products, acceptance criteria, assumptions and vehicle conventions. The [mission files](../../../Documents/ChatGPT%20sources/MBARI/docs/missions/) and [study profiles](../../../Documents/ChatGPT%20sources/MBARI/docs/profiles/) belong to those experiments, not the standalone planner.
- [How the simplified bathymetries were fitted](../../../python_projects/offline_cpp/docs/simplified_bathymetry.txt); see [the bundled inputs](example_maps.md) for what ships with C++.
- [Scientific review, Sep 24](../../../python_projects/offline_cpp/docs/scientific_review_20260924.md): motivation and limitations at that date. The [heading correction](../../../python_projects/offline_cpp/docs/heading_correction_and_route_results_20260924.md) records a subsequent fix.

## Methods and comparisons in the Python study

| Question | Original documentation |
| --- | --- |
| How do we connect the regional tracks? | [Route ordering](../../../python_projects/offline_cpp/docs/route_ordering.md) and [Fermat connectors](../../../python_projects/offline_cpp/docs/fermat_connectors.md). The [earlier circular-arc trial](../../../python_projects/offline_cpp/docs/smooth_arc_route_results_20260925.md) is historical. |
| What is counted as covered or qualified? | [Coverage definitions](../../../python_projects/offline_cpp/docs/route_coverage_metrics.md) and [mapping-quality calculation](../../../python_projects/offline_cpp/docs/mapping_quality_calculation.md). The latter reports alignment-qualified area, not measured image quality. |
| Is extra survey distance a fair comparison? | [Length-matched baseline](../../../python_projects/offline_cpp/docs/length_matched_comparison.md); [Case 1 boundary study](../../../Documents/ChatGPT%20sources/MBARI/docs/results/case1_t1_routes_boundary/README.txt); [targeted additional passes](../../../Documents/ChatGPT%20sources/MBARI/docs/results/case1_t1_targeted_comparison/RESULTS.txt). |
| How is Task 1 multibeam quality screened? | [Screening method](../../../Documents/ChatGPT%20sources/MBARI/docs/results/case1_t1_multibeam_screen/METHOD.txt) and [results](../../../Documents/ChatGPT%20sources/MBARI/docs/results/case1_t1_multibeam_screen/RESULTS.txt). Check acquisition and connector rules for the specific study before comparing percentages. |
| How is energy estimated? | [LASAUV energy integration and assumptions](../../../python_projects/offline_cpp/docs/lasauv_energy_integration.md). |
| Where is the channel/curvature comparison? | [Stage-2 segmentation review and corrected experiment](../../../python_projects/offline_cpp/docs/cpp_segmentation_review_20261117.md). This supersedes the ablation interpretation in the [earlier curvature report](../../../python_projects/offline_cpp/docs/curvature_review_20261117.md). |

## Interface and verification

- [MB-System panel: equipment selection, build and observed behavior](../../../Documents/ChatGPT%20sources/MBARI/MB-System-planner-shell/src/mbgrdviz/README.equipment.md). This is the implemented panel, not the old implementation prompt.
- [Original integration report](../../../Documents/ChatGPT%20sources/MBARI/docs/mbsystem_planner_integration_report.tex) and [supervisor report](../../../Documents/ChatGPT%20sources/MBARI/docs/mbsystem_planning_supervisor_report.tex).
- [Research-side C++ comparison instructions](../../../python_projects/offline_cpp/tests/cpp_reference/README.md); independent [terrain edge-case audit](../../../Documents/ChatGPT%20sources/MBARI/docs/results/native_terrain_edge_audit/README.md) and [route/graph audit](../../../Documents/ChatGPT%20sources/MBARI/docs/results/native_route_graph_audit/README.md). Read these alongside the [native verification records](verification/README.md) to distinguish the original reproducers from the fixes.
