cmake_minimum_required(VERSION 3.16)
project(offline_equipment_config VERSION 0.1.0 LANGUAGES CXX)

# Qt Core is already used by the MB-System planning panel. No GUI application
# or network dependency is needed to load these files or run the tests.
find_package(Qt6 6.2 REQUIRED COMPONENTS Core)
add_library(offline_equipment_config
    src/config_loader.cpp
    src/sensor_loader.cpp
    src/config_summary.cpp)
add_library(offline::equipment_config ALIAS offline_equipment_config)
target_compile_features(offline_equipment_config PUBLIC cxx_std_17)
target_include_directories(offline_equipment_config PUBLIC include)
target_link_libraries(offline_equipment_config PRIVATE Qt6::Core)
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(offline_equipment_config PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_executable(equipment_inspect src/main.cpp)
target_link_libraries(equipment_inspect PRIVATE offline::equipment_config)

include(CTest)
if(BUILD_TESTING)
    add_executable(equipment_config_tests tests/config_tests.cpp)
    target_link_libraries(equipment_config_tests PRIVATE offline::equipment_config Qt6::Core)
    add_test(NAME equipment_config_tests COMMAND equipment_config_tests
        "${CMAKE_CURRENT_SOURCE_DIR}/../config/shared/equipment")
endif()
