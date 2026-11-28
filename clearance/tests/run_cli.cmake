# Runs clearance_map on the Case 1 example into a fresh directory, then checks that it
# refuses to reuse that directory. Numbers are checked by clearance_case_tests.
file(REMOVE_RECURSE "${OUTPUT}")
set(arguments
    --dem "${SOURCE}/examples/Case1/simplified.tif"
    --envelope "${SOURCE}/config/shared/equipment/geometry/rov_assembly_box.json"
    --margin-horizontal 1.0 --margin-vertical 0.5 --standoff 3.0 --max-range 3.67
    --per-heading --output "${OUTPUT}")
execute_process(COMMAND "${BINARY}" ${arguments} RESULT_VARIABLE status)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "clearance_map failed with status ${status}")
endif()
foreach(name summary.json relief_best_fixed_heading.tif lift_best_fixed_heading.tif
             floor_best_fixed_heading.tif classes_best_fixed_heading.tif
             classes_per_cell_best_heading.tif heading_per_cell_least_relief.tif
             relief_heading_000.000.tif relief_heading_165.000.tif)
    if(NOT EXISTS "${OUTPUT}/${name}")
        message(FATAL_ERROR "Missing output: ${name}")
    endif()
endforeach()
execute_process(COMMAND "${BINARY}" ${arguments} RESULT_VARIABLE status ERROR_QUIET)
if(status EQUAL 0)
    message(FATAL_ERROR "clearance_map reused an existing output directory")
endif()
