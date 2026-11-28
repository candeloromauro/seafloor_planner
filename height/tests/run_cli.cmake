# Runs route_height on a straight line across the Case 1 example map into a fresh
# directory, then checks that it refuses to reuse that directory. Numbers are checked
# by height_tests and by the comparison in research/route_height.
file(REMOVE_RECURSE "${OUTPUT}" "${OUTPUT}_stations.csv")
set(rows "s_m,east_m,north_m,heading_rad,kind\n")
foreach(i RANGE 0 100)
    math(EXPR east "562640 + ${i}")
    string(APPEND rows "${i},${east},4030440.25,0,survey\n")
endforeach()
file(WRITE "${OUTPUT}_stations.csv" "${rows}")
set(arguments
    --dem "${SOURCE}/examples/Case1/simplified.tif" --stations "${OUTPUT}_stations.csv"
    --envelope "${SOURCE}/config/shared/equipment/geometry/rov_assembly_box.json"
    --margin-horizontal 1.0 --margin-vertical 0.5 --standoff 3.0 --max-range 3.67
    --max-grade 1.0 --speed 0.2 --acceleration 0.05 --max-vertical-speed 0.2
    --yaw-rate 10 --yaw-acceleration 5 --pitch-rate 2 --pitch-acceleration 1
    --output "${OUTPUT}")
execute_process(COMMAND "${BINARY}" ${arguments} RESULT_VARIABLE status)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "route_height failed with status ${status}")
endif()
foreach(name summary.json stations_height.csv)
    if(NOT EXISTS "${OUTPUT}/${name}")
        message(FATAL_ERROR "Missing output: ${name}")
    endif()
endforeach()
file(STRINGS "${OUTPUT}/stations_height.csv" lines)
list(LENGTH lines count)
if(NOT count EQUAL 102)
    message(FATAL_ERROR "Expected a header and 101 stations, found ${count} lines")
endif()
execute_process(COMMAND "${BINARY}" ${arguments} RESULT_VARIABLE status ERROR_QUIET)
if(status EQUAL 0)
    message(FATAL_ERROR "route_height reused an existing output directory")
endif()
