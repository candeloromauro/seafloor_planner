cmake_minimum_required(VERSION 3.16)
project(seafloor_planner VERSION 0.2.0 LANGUAGES CXX)

include(CTest)
option(OFFLINE_ENABLE_SANITIZERS "Enable address and undefined-behaviour checks" OFF)
if(OFFLINE_ENABLE_SANITIZERS AND CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
endif()

add_subdirectory(equipment_config)
add_subdirectory(terrain)
add_subdirectory(routing)
add_subdirectory(acquisition)

if(BUILD_TESTING)
    find_package(Qt6 6.2 REQUIRED COMPONENTS Core)
    add_executable(profile_roundtrip_tests tests/profile_roundtrip.cpp)
    target_include_directories(profile_roundtrip_tests PRIVATE common/include)
    target_link_libraries(profile_roundtrip_tests PRIVATE Qt6::Core)
    add_test(NAME profile_roundtrip COMMAND profile_roundtrip_tests
        $<TARGET_FILE:terrain_analyze> $<TARGET_FILE:global_route> "${PROJECT_SOURCE_DIR}")
endif()
