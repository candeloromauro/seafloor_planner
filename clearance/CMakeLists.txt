cmake_minimum_required(VERSION 3.16)
project(offline_clearance VERSION 0.1.0 LANGUAGES CXX)

# Part of the planner build once the root CMakeLists.txt has
#     add_subdirectory(clearance)   # after add_subdirectory(terrain)
# Until then it also configures on its own, from the project root:
#     cmake -S clearance -B build_clearance && cmake --build build_clearance
# (a build directory of its own, so it cannot collide with the planner's build/).
# In that case the terrain library it depends on is built here too, without its tests.
if(NOT TARGET offline::terrain)
    set(BUILD_TESTING OFF)
    add_subdirectory(../terrain "${CMAKE_CURRENT_BINARY_DIR}/terrain" EXCLUDE_FROM_ALL)
    unset(BUILD_TESTING)
endif()
include(CTest)

find_package(GDAL REQUIRED)
find_package(Qt6 6.2 REQUIRED COMPONENTS Core)

# The numerical library has no Qt or GDAL dependency, like offline_terrain, so the
# MB-System panel can call the same calculation. File formats and the CLI are separate.
add_library(offline_clearance src/free_space.cpp)
add_library(offline::clearance ALIAS offline_clearance)
target_compile_features(offline_clearance PUBLIC cxx_std_17)
target_include_directories(offline_clearance PUBLIC include)
target_link_libraries(offline_clearance PUBLIC offline::terrain)

add_library(offline_clearance_io src/envelope_io.cpp)
target_link_libraries(offline_clearance_io PUBLIC offline::clearance PRIVATE Qt6::Core)

add_executable(clearance_map src/main.cpp)
target_link_libraries(clearance_map PRIVATE offline_clearance_io offline_terrain_io
                                            Qt6::Core GDAL::GDAL)

foreach(target offline_clearance offline_clearance_io clearance_map)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
    endif()
endforeach()

if(BUILD_TESTING)
    add_executable(clearance_tests tests/clearance_tests.cpp)
    target_link_libraries(clearance_tests PRIVATE offline::clearance)
    add_test(NAME clearance_geometry COMMAND clearance_tests)
    # Shipped envelopes and example maps against the Python reference counts.
    add_executable(clearance_case_tests tests/case_tests.cpp)
    target_link_libraries(clearance_case_tests PRIVATE offline_clearance_io offline_terrain_io
                                                       Qt6::Core GDAL::GDAL)
    add_test(NAME clearance_cases COMMAND clearance_case_tests "${CMAKE_CURRENT_SOURCE_DIR}/..")
    add_test(NAME clearance_cli_help COMMAND clearance_map --help)
    add_test(NAME clearance_cli_case1 COMMAND ${CMAKE_COMMAND}
        "-DBINARY=$<TARGET_FILE:clearance_map>" "-DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}/.."
        "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/test_runs/case1"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/run_cli.cmake")
endif()
