#include "simulation/simulation_runner.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {

using warpcad::math::Vec3;
using warpcad::physics::ConservationTag;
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

void expect_vec_near(const Vec3& a, const Vec3& b, double tol, const char* label) {
    const double err = (a - b).norm();
    if (!std::isfinite(err) || err > tol) {
        std::cerr << "FAIL [" << label << "]: err=" << err << " > " << tol << "\n";
        ++g_failures;
    }
}

void test_vector6_inertial_coast() {
    ScenarioConfig cfg;
    cfg.central_body = warpcad::physics::vacuum_zero_gravity();
    cfg.dry_mass_kg = 1200.0;
    cfg.initial_propellant_mass_kg = 0.0;
    cfg.initial_position_m = {1000.0, -2000.0, 3000.0};
    cfg.initial_velocity_m_s = {15.5, -4.2, 8.8};
    cfg.rk45.h_max_s = 1000.0;

    SimulationRunner runner(cfg);
    constexpr double kDuration = 10000.0;
    const auto st = runner.run_until(kDuration);
    expect_true(st == SimStatus::Completed, "coast completed");

    const auto snap = runner.snapshot();
    const Vec3 r_exp = cfg.initial_position_m + cfg.initial_velocity_m_s * kDuration;
    expect_vec_near(snap.telemetry.position_m, r_exp, 1e-9, "coast position exact");
    expect_vec_near(snap.telemetry.velocity_m_s, cfg.initial_velocity_m_s, 1e-12, "coast velocity exact");

    // all four quantities must be conserved_check in force-free vacuum
    expect_true(snap.telemetry.conservation.linear_momentum == ConservationTag::ConservedCheck,
                "coast linear momentum conserved_check");
    expect_true(snap.telemetry.conservation.angular_momentum == ConservationTag::ConservedCheck,
                "coast angular momentum conserved_check");
    expect_true(snap.telemetry.conservation.orbital_specific_energy == ConservationTag::ConservedCheck,
                "coast specific energy conserved_check");
    expect_true(snap.telemetry.conservation.total_mechanical_energy == ConservationTag::ConservedCheck,
                "coast mechanical energy conserved_check");
}

void test_external_pulse_and_determinism() {
    // constant external force f = 100 n along +x for 10s on 1000 kg -> a = 0.1 m/s^2
    ScenarioConfig cfg;
    cfg.central_body = warpcad::physics::vacuum_zero_gravity();
    cfg.dry_mass_kg = 1000.0;
    cfg.initial_propellant_mass_kg = 0.0;
    cfg.external_pulses.push_back({5.0, 15.0, {100.0, 0.0, 0.0}});

    SimulationRunner r1(cfg);
    SimulationRunner r2(cfg);
    expect_true(r1.run_until(25.0) == SimStatus::Completed, "pulse run 1 completed");
    expect_true(r2.run_until(25.0) == SimStatus::Completed, "pulse run 2 completed");

    const auto s1 = r1.snapshot();
    const auto s2 = r2.snapshot();

    // v_x = 1.0 m/s, x = 0.5*0.1*10^2 + 1.0*10 = 15.0 m
    expect_vec_near(s1.telemetry.velocity_m_s, {1.0, 0.0, 0.0}, 1e-12, "pulse final velocity");
    expect_vec_near(s1.telemetry.position_m, {15.0, 0.0, 0.0}, 1e-10, "pulse final position");
    expect_true(s1.telemetry.conservation.linear_momentum == ConservationTag::DiagnosticOnly,
                "pulse tags linear momentum diagnostic_only");
    expect_true(s1.telemetry.conservation.total_mechanical_energy == ConservationTag::DiagnosticOnly,
                "pulse tags energy diagnostic_only");

    // determinism: identical config produces identical final state
    expect_vec_near(s1.telemetry.position_m, s2.telemetry.position_m, 0.0, "deterministic position");
    expect_vec_near(s1.telemetry.velocity_m_s, s2.telemetry.velocity_m_s, 0.0, "deterministic velocity");
    expect_true(s1.accepted_steps == s2.accepted_steps, "deterministic step count");
}

void test_invalid_config_rejected() {
    bool threw = false;
    try {
        ScenarioConfig bad;
        bad.dry_mass_kg = 0.0;
        SimulationRunner r(bad);
        (void)r;
    } catch (const std::domain_error&) {
        threw = true;
    }
    expect_true(threw, "reject zero dry mass");

    bool threw_neg_prop = false;
    try {
        ScenarioConfig bad;
        bad.dry_mass_kg = 500.0;
        bad.initial_propellant_mass_kg = -1.0;
        SimulationRunner r(bad);
        (void)r;
    } catch (const std::domain_error&) {
        threw_neg_prop = true;
    }
    expect_true(threw_neg_prop, "reject negative propellant");
}

} // namespace

int main() {
    test_vector6_inertial_coast();
    test_external_pulse_and_determinism();
    test_invalid_config_rejected();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_inertial_coast\n";
    return EXIT_SUCCESS;
}
