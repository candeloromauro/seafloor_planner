find_package(GDAL REQUIRED)
find_package(Qt6 6.2 REQUIRED COMPONENTS Core)

# The numerical library has no Qt or GDAL dependency. File formats and the CLI
# are separate so the same calculations can later be called by the MB-System UI.
add_library(offline_terrain src/filters.cpp src/features.cpp src/policy.cpp
                            src/slic.cpp src/segmentation.cpp src/region_merge.cpp
                            src/region_geometry.cpp src/planning_regions.cpp src/knolls.cpp src/survey_strips.cpp)
add_library(offline::terrain ALIAS offline_terrain)
target_compile_features(offline_terrain PUBLIC cxx_std_17)
target_include_directories(offline_terrain PUBLIC include ${CMAKE_CURRENT_SOURCE_DIR}/../common/include)

add_library(offline_terrain_io src/raster_io.cpp src/settings.cpp
    src/preparation.cpp src/preparation_settings.cpp src/physical_scales.cpp src/cleanup_io.cpp src/knoll_io.cpp)
target_link_libraries(offline_terrain_io PUBLIC offline::terrain PRIVATE GDAL::GDAL Qt6::Core)

add_executable(terrain_analyze src/main.cpp)
target_link_libraries(terrain_analyze PRIVATE offline_terrain_io Qt6::Core)

foreach(target offline_terrain offline_terrain_io terrain_analyze)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
    endif()
endforeach()

if(BUILD_TESTING)
    add_executable(knoll_tests tests/knoll_tests.cpp)
    target_link_libraries(knoll_tests PRIVATE offline::terrain)
    add_test(NAME knoll_tests COMMAND knoll_tests)
    add_executable(strip_tests tests/strip_tests.cpp)
    target_link_libraries(strip_tests PRIVATE offline::terrain)
    add_test(NAME strip_tests COMMAND strip_tests)
    add_executable(cleanup_tests tests/cleanup_tests.cpp)
    target_link_libraries(cleanup_tests PRIVATE offline::terrain)
    add_test(NAME cleanup_tests COMMAND cleanup_tests)
    add_executable(terrain_tests tests/terrain_tests.cpp)
    target_link_libraries(terrain_tests PRIVATE offline::terrain)
    add_test(NAME terrain_tests COMMAND terrain_tests)
    add_executable(segmentation_tests tests/segmentation_tests.cpp)
    target_link_libraries(segmentation_tests PRIVATE offline::terrain)
    add_test(NAME segmentation_tests COMMAND segmentation_tests)
    add_executable(preparation_tests tests/preparation_tests.cpp)
    target_link_libraries(preparation_tests PRIVATE offline_terrain_io GDAL::GDAL Qt6::Core)
    add_test(NAME preparation_tests COMMAND preparation_tests "${CMAKE_CURRENT_SOURCE_DIR}/..")
    add_test(NAME terrain_cli_help COMMAND terrain_analyze --help)
    add_executable(terrain_output_tests tests/output_tests.cpp)
    target_link_libraries(terrain_output_tests PRIVATE offline_terrain_io Qt6::Core)
    foreach(case 1 2 3)
        add_test(NAME pipeline_case${case} COMMAND ${CMAKE_COMMAND}
            "-DBINARY=$<TARGET_FILE:terrain_analyze>" "-DCHECKER=$<TARGET_FILE:terrain_output_tests>"
            "-DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}/.."
            "-DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/../examples/Case${case}/simplified.tif"
            "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/test_runs/case${case}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/run_pipeline.cmake")
    endforeach()
    add_test(NAME pipeline_raw_grd COMMAND ${CMAKE_COMMAND}
        "-DBINARY=$<TARGET_FILE:terrain_analyze>" "-DCHECKER=$<TARGET_FILE:terrain_output_tests>"
        "-DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}/.." -DPREPARE=ON
        "-DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/../examples/Case1/ZTopoInt.grd"
        "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/test_runs/raw_case1"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/run_pipeline.cmake")
endif()
