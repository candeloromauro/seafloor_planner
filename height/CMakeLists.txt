cmake_minimum_required(VERSION 3.16)
project(offline_height VERSION 0.1.0 LANGUAGES CXX)

# Part of the planner build once the root CMakeLists.txt has
#     add_subdirectory(clearance)   # after add_subdirectory(terrain)
#     add_subdirectory(height)      # after clearance
# Until then it also configures on its own, from the project root:
#     cmake -S height -B build_height && cmake --build build_height
# (a build directory of its own, so it cannot collide with the planner's build/).
# In that case the terrain and clearance libraries are built here too, without
# their tests and tools.
if(NOT TARGET offline::terrain)
    set(BUILD_TESTING OFF)
    add_subdirectory(../terrain "${CMAKE_CURRENT_BINARY_DIR}/terrain" EXCLUDE_FROM_ALL)
    unset(BUILD_TESTING)
endif()
if(NOT TARGET offline::clearance)
    set(BUILD_TESTING OFF)
    add_subdirectory(../clearance "${CMAKE_CURRENT_BINARY_DIR}/clearance" EXCLUDE_FROM_ALL)
    unset(BUILD_TESTING)
endif()
include(CTest)

find_package(GDAL REQUIRED)
find_package(Qt6 6.2 REQUIRED COMPONENTS Core)

# The numerical library has no Qt or GDAL dependency, like offline_clearance.
add_library(offline_height src/route_height.cpp)
add_library(offline::height ALIAS offline_height)
target_compile_features(offline_height PUBLIC cxx_std_17)
target_include_directories(offline_height PUBLIC include)
target_link_libraries(offline_height PUBLIC offline::clearance offline::terrain)

add_library(offline_height_io src/stations_io.cpp)
target_include_directories(offline_height_io PUBLIC src)
target_link_libraries(offline_height_io PUBLIC offline::height)

add_executable(route_height src/main.cpp)
target_link_libraries(route_height PRIVATE offline_height_io offline_clearance_io
                                           offline_terrain_io Qt6::Core GDAL::GDAL)

foreach(target offline_height offline_height_io route_height)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
    endif()
endforeach()

if(BUILD_TESTING)
    add_executable(height_tests tests/height_tests.cpp)
    target_link_libraries(height_tests PRIVATE offline_height_io)
    add_test(NAME height_geometry COMMAND height_tests)
    add_test(NAME height_cli_help COMMAND route_height --help)
    add_test(NAME height_cli_case1 COMMAND ${CMAKE_COMMAND}
        "-DBINARY=$<TARGET_FILE:route_height>" "-DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}/.."
        "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/test_runs/case1"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/run_cli.cmake")
endif()
