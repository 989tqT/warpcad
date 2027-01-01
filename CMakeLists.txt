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

    add_executable(test_inertial_coast tests/analytical/test_inertial_coast.cpp)
    target_link_libraries(test_inertial_coast PRIVATE warpcad_core)
    add_test(NAME analytical_inertial_coast COMMAND test_inertial_coast)

    add_executable(test_kepler_orbit tests/analytical/test_kepler_orbit.cpp)
    target_link_libraries(test_kepler_orbit PRIVATE warpcad_core)
    add_test(NAME analytical_kepler_orbit COMMAND test_kepler_orbit)

    add_executable(test_orbital_elements tests/analytical/test_orbital_elements.cpp)
    target_link_libraries(test_orbital_elements PRIVATE warpcad_core)
    add_test(NAME analytical_orbital_elements COMMAND test_orbital_elements)

    add_executable(test_tsiolkovsky tests/analytical/test_tsiolkovsky.cpp)
    target_link_libraries(test_tsiolkovsky PRIVATE warpcad_core)
    add_test(NAME analytical_tsiolkovsky COMMAND test_tsiolkovsky)

    add_executable(test_integrator_convergence tests/numerical/test_integrator_convergence.cpp)
    target_link_libraries(test_integrator_convergence PRIVATE warpcad_core)
    add_test(NAME numerical_integrator_convergence COMMAND test_integrator_convergence)

    add_executable(test_assembly_mass_shift tests/analytical/test_assembly_mass_shift.cpp)
    target_link_libraries(test_assembly_mass_shift PRIVATE warpcad_core)
    add_test(NAME analytical_assembly_mass_shift COMMAND test_assembly_mass_shift)

    add_executable(test_rigid_body_6dof tests/analytical/test_rigid_body_6dof.cpp)
    target_link_libraries(test_rigid_body_6dof PRIVATE warpcad_core)
    add_test(NAME analytical_rigid_body_6dof COMMAND test_rigid_body_6dof)

    add_executable(test_rigid_body_convergence tests/numerical/test_rigid_body_convergence.cpp)
    target_link_libraries(test_rigid_body_convergence PRIVATE warpcad_core)
    add_test(NAME numerical_rigid_body_convergence COMMAND test_rigid_body_convergence)

    add_executable(test_rigid_body_coupled tests/analytical/test_rigid_body_coupled.cpp)
    target_link_libraries(test_rigid_body_coupled PRIVATE warpcad_core)
    add_test(NAME analytical_rigid_body_coupled COMMAND test_rigid_body_coupled)

    add_executable(test_variable_mass_6dof tests/analytical/test_variable_mass_6dof.cpp)
    target_link_libraries(test_variable_mass_6dof PRIVATE warpcad_core)
    add_test(NAME analytical_variable_mass_6dof COMMAND test_variable_mass_6dof)

    add_executable(test_time_and_ephemeris tests/unit/test_time_and_ephemeris.cpp)
    target_link_libraries(test_time_and_ephemeris PRIVATE warpcad_core)
    add_test(NAME unit_time_and_ephemeris COMMAND test_time_and_ephemeris)

    add_executable(test_multibody_gravity tests/analytical/test_multibody_gravity.cpp)
    target_link_libraries(test_multibody_gravity PRIVATE warpcad_core)
    add_test(NAME analytical_multibody_gravity COMMAND test_multibody_gravity)

    add_executable(test_multibody_runners tests/analytical/test_multibody_runners.cpp)
    target_link_libraries(test_multibody_runners PRIVATE warpcad_core)
    add_test(NAME analytical_multibody_runners COMMAND test_multibody_runners)

    add_executable(test_jet_damping tests/analytical/test_jet_damping.cpp)
    target_link_libraries(test_jet_damping PRIVATE warpcad_core)
    add_test(NAME analytical_jet_damping COMMAND test_jet_damping)

    add_executable(test_actuators_6dof tests/analytical/test_actuators_6dof.cpp)
    target_link_libraries(test_actuators_6dof PRIVATE warpcad_core)
    add_test(NAME analytical_actuators_6dof COMMAND test_actuators_6dof)

    add_executable(test_perturbations tests/analytical/test_perturbations.cpp)
    target_link_libraries(test_perturbations PRIVATE warpcad_core)
    add_test(NAME analytical_perturbations COMMAND test_perturbations)

    add_executable(test_phase4_coupled tests/numerical/test_phase4_coupled.cpp)
    target_link_libraries(test_phase4_coupled PRIVATE warpcad_core)
    add_test(NAME numerical_phase4_coupled COMMAND test_phase4_coupled)

    add_executable(test_thermal_network tests/analytical/test_thermal_network.cpp)
    target_link_libraries(test_thermal_network PRIVATE warpcad_core)
    add_test(NAME analytical_thermal_network COMMAND test_thermal_network)
endif()
