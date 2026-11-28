# Seafloor planner documentation

| I want to... | Start here |
| --- | --- |
| Build the C++ tools, run a map, or interpret an output | [Planner guide](planner_guide.md): first run, processing stages, output files and limits |
| Change a threshold, survey setting or search limit | [Parameter guide](parameter_guide.md): each question links to the JSONC file that owns the setting |
| Choose a map or add a new one | [Example maps and boundaries](example_maps.md) and [adding a case](planner_guide.md#configuration-boundaries) |
| Understand the vehicles, LASS, sensor frames or limits | [Equipment profiles](equipment/README.md), [assumptions and missing measurements](equipment/DATA_REVIEW.md), [source review](equipment/SOURCE_REVIEW_20261112.md) |
| Load equipment in C++ | [Loader guide](equipment/loader.md): CLI, API, diagnostics and validation |
| Diagnose a frozen multibeam route | [T1 acoustic screen](t1_multibeam_screen.md): inputs, joint gates and the distinction between a passing hit and a qualified mapping product |
| Check a numerical result or reproduce a regression | [Verification records](verification/README.md), ordered by processing stage |
| Find the task specification, manuscript, adaptive-route studies or MB-System panel | [Related research and integration](related_work.md), with links to the original documents |

The guides above describe the standalone tools. Verification records report
specific builds and settings. Research results are kept separately so, for example,
a coverage estimate from the Python study is not mistaken for a C++ route output.

Third-party notices stay with the implementations: [terrain/SLIC](../terrain/THIRD_PARTY_NOTICES.md)
and [routing](../routing/PYTHONROBOTICS_LICENSE.txt).
