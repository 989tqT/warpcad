#include "simulation/simulation_runner.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {

using warpcad::physics::ConservationTag;
using warpcad::physics::exhaust_velocity_m_s;
using warpcad::physics::mass_flow_rate_kg_s;
using warpcad::physics::remaining_burn_time_s;
using warpcad::simulation::ScenarioConfig;
using warpcad::simulation::SimStatus;
using warpcad::simulation::SimulationRunner;

int g_failures = 0;

void expect_true(bool cond, const char* label) {
    if (!cond) {
        std::cerr << "FAIL [" << label << "]\n";
        ++g_failures;
    }
}

void expect_near(double a, double b, double tol, const char* label) {
    if (!std::isfinite(a) || !std::isfinite(b) || std::abs(a - b) > tol) {
        std::cerr << "FAIL [" << label << "]: got " << a << ", expected " << b
                  << " (diff=" << std::abs(a - b) << " > " << tol << ")\n";
        ++g_failures;
    }
}

void test_vector3_tsiolkovsky_burn_and_flameout() {
    constexpr double kDry = 1000.0;
    constexpr double kProp0 = 500.0;
    constexpr double kThrust = 10000.0;
    constexpr double kIsp = 320.0;

    // wolfram + python verified reference values
    constexpr double kVeRef = 3138.128;
    constexpr double kMdotRef = 3.186613165556026;
    constexpr double kTburnRef = 156.9064;
    constexpr double kDvRef = 1272.401408777258;
    constexpr double kXburnRef = 93096.5184068642;

    expect_near(exhaust_velocity_m_s(kIsp), kVeRef, 1e-9, "exhaust velocity");
    expect_near(mass_flow_rate_kg_s(kThrust, kIsp), kMdotRef, 1e-12, "mass flow rate");
    expect_near(remaining_burn_time_s(kProp0, kMdotRef), kTburnRef, 1e-9, "burn duration");

    ScenarioConfig cfg;
    cfg.central_body = warpcad::physics::vacuum_zero_gravity();
    cfg.dry_mass_kg = kDry;
    cfg.initial_propellant_mass_kg = kProp0;
    cfg.engine.max_thrust_vac_n = kThrust;
    cfg.engine.isp_vac_s = kIsp;
    cfg.engine.throttle = 1.0;
    cfg.engine.direction_i = {1.0, 0.0, 0.0};
    // deliberately span past flameout so runner must split exactly at depletion
    cfg.burn_windows.push_back({0.0, 300.0});
    cfg.rk45.rtol = 1e-11;
    cfg.rk45.atol_pos_m = 1e-7;
    cfg.rk45.atol_vel_m_s = 1e-10;
    cfg.rk45.atol_mass_kg = 1e-12;

    SimulationRunner runner(cfg);
    expect_true(runner.run_until(kTburnRef) == SimStatus::Completed, "burn to flameout completed");
    const auto burn_snap = runner.snapshot();
    expect_true(burn_snap.engine_flameout, "flameout flag raised");
    expect_near(burn_snap.telemetry.propellant_mass_kg, 0.0, 0.0, "exact zero propellant at flameout");
    expect_near(burn_snap.telemetry.total_mass_kg, kDry, 0.0, "total mass equals dry mass");
    expect_near(burn_snap.telemetry.velocity_m_s.x, kDvRef, 1e-6, "tsiolkovsky delta-v");
    expect_near(burn_snap.telemetry.position_m.x, kXburnRef, 1e-3, "analytical burn position");
    expect_true(burn_snap.telemetry.conservation.linear_momentum == ConservationTag::DiagnosticOnly,
                "burn tags linear momentum diagnostic_only");
    expect_true(burn_snap.telemetry.conservation.orbital_specific_energy == ConservationTag::DiagnosticOnly,
                "burn tags energy diagnostic_only");

    // post-burn coast 100s with burn window still open must exert zero thrust
    expect_true(runner.run_until(kTburnRef + 100.0) == SimStatus::Completed, "post-burn coast completed");
    const auto coast_snap = runner.snapshot();
    expect_near(coast_snap.telemetry.thrust_force_n.norm(), 0.0, 0.0, "zero thrust post-flameout");
    expect_near(coast_snap.telemetry.propellant_mass_kg, 0.0, 0.0, "propellant stays zero");
    expect_near(coast_snap.telemetry.velocity_m_s.x, burn_snap.telemetry.velocity_m_s.x, 1e-12,
                "velocity constant post-burn");
    expect_near(coast_snap.telemetry.position_m.x,
                burn_snap.telemetry.position_m.x + burn_snap.telemetry.velocity_m_s.x * 100.0,
                1e-9, "position advances ballistically post-burn");
}

void test_total_mass_uses_dry_plus_prop() {
    // half-burn window checks m = m_dry + m_prop is used (not m_prop alone)
    ScenarioConfig cfg;
    cfg.dry_mass_kg = 1000.0;
    cfg.initial_propellant_mass_kg = 500.0;
    cfg.engine.max_thrust_vac_n = 10000.0;
    cfg.engine.isp_vac_s = 320.0;
    cfg.engine.throttle = 1.0;
    cfg.engine.direction_i = {1.0, 0.0, 0.0};
    cfg.burn_windows.push_back({10.0, 50.0});

    SimulationRunner runner(cfg);
    // before ignition: zero thrust, zero depletion
    expect_true(runner.run_until(10.0) == SimStatus::Completed, "pre-ignition completed");
    expect_near(runner.snapshot().telemetry.propellant_mass_kg, 500.0, 0.0, "no drain before ignition");

    // 40s burn then cutoff at t=50
    expect_true(runner.run_until(60.0) == SimStatus::Completed, "scheduled cutoff completed");
    const auto snap = runner.snapshot();
    const double mdot = mass_flow_rate_kg_s(10000.0, 320.0);
    const double mf_expected = 1500.0 - mdot * 40.0;
    const double dv_expected = exhaust_velocity_m_s(320.0) * std::log(1500.0 / mf_expected);
    expect_near(snap.telemetry.total_mass_kg, mf_expected, 1e-9, "total mass after partial burn");
    expect_near(snap.telemetry.velocity_m_s.x, dv_expected, 1e-6, "partial burn dv matches total mass");
    expect_true(!snap.engine_flameout, "no flameout on scheduled shutdown");
    expect_near(snap.telemetry.thrust_force_n.norm(), 0.0, 0.0, "zero thrust after cutoff");
}

} // namespace

int main() {
    test_vector3_tsiolkovsky_burn_and_flameout();
    test_total_mass_uses_dry_plus_prop();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_tsiolkovsky\n";
    return EXIT_SUCCESS;
}
