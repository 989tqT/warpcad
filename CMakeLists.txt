cmake_minimum_required(VERSION 3.20)
project(warpcad_core VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# core static library: zero dependency on qt, occt, or basilisk
add_library(warpcad_core STATIC
    core/validation/json.cpp
    core/project/project_validator.cpp
)
target_include_directories(warpcad_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

if(MSVC)
    target_compile_options(warpcad_core PUBLIC /W4 /permissive- /EHsc /utf-8)
else()
    target_compile_options(warpcad_core PUBLIC -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(test_math_units tests/unit/test_math_units.cpp)
    target_link_libraries(test_math_units PRIVATE warpcad_core)
    add_test(NAME unit_math_units COMMAND test_math_units)

    add_executable(test_project_validator tests/unit/test_project_validator.cpp)
    target_link_libraries(test_project_validator PRIVATE warpcad_core)
    add_test(NAME unit_project_validator COMMAND test_project_validator)

    add_executable(test_mass_properties tests/analytical/test_mass_properties.cpp)
    target_link_libraries(test_mass_properties PRIVATE warpcad_core)
    add_test(NAME analytical_mass_properties COMMAND test_mass_properties)
endif()
