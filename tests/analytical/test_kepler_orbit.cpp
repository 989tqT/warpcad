#include "simulation/simulation_runner.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {

using warpcad::math::Vec3;
using warpcad::physics::ConservationTag;
using warpcad::physics::earth_j2000;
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

void expect_vec_near(const Vec3& a, const Vec3& b, double tol, const char* label) {
    const double err = (a - b).norm();
    if (!std::isfinite(err) || err > tol) {
        std::cerr << "FAIL [" << label << "]: err=" << err << " > " << tol << "\n";
        ++g_failures;
    }
}

void test_vector1_leo_circular() {
    ScenarioConfig cfg;
    cfg.central_body = earth_j2000();
    cfg.dry_mass_kg = 1000.0;
    cfg.initial_position_m = {6778137.0, 0.0, 0.0};
    cfg.initial_velocity_m_s = {0.0, 7668.558175407055, 0.0};
    cfg.rk45.rtol = 1e-11;
    cfg.rk45.atol_pos_m = 1e-6;
    cfg.rk45.atol_vel_m_s = 1e-9;

    constexpr double kPeriod = 5553.624271252228;
    constexpr double kEps0 = -29403392.24480119;

    SimulationRunner runner(cfg);
    const auto h0 = runner.snapshot().telemetry.angular_momentum_kg_m2_s.norm();

    // quarter period
    expect_true(runner.run_until(0.25 * kPeriod) == SimStatus::Completed, "leo t/4 completed");
    auto snap = runner.snapshot();
    expect_vec_near(snap.telemetry.position_m, {0.0, 6778137.0, 0.0}, 1.0, "leo t/4 position");
    expect_vec_near(snap.telemetry.velocity_m_s, {-7668.558175407055, 0.0, 0.0}, 1e-3, "leo t/4 velocity");

    // 10 full orbits
    expect_true(runner.run_until(10.0 * kPeriod) == SimStatus::Completed, "leo 10t completed");
    snap = runner.snapshot();
    expect_vec_near(snap.telemetry.position_m, cfg.initial_position_m, 1.0, "leo 10t position");
    expect_vec_near(snap.telemetry.velocity_m_s, cfg.initial_velocity_m_s, 1e-3, "leo 10t velocity");

    const double eps_rel = std::abs((snap.telemetry.orbital_specific_energy_j_kg - kEps0) / kEps0);
    const double h_rel = std::abs((snap.telemetry.angular_momentum_kg_m2_s.norm() - h0) / h0);
    std::cout << "LEO 10T: pos_err=" << (snap.telemetry.position_m - cfg.initial_position_m).norm()
              << " m, eps_rel=" << eps_rel << ", h_rel=" << h_rel << "\n";
    expect_true(eps_rel <= 1e-9, "leo 10t specific energy conserved");
    expect_true(h_rel <= 1e-9, "leo 10t angular momentum conserved");

    // central static gravity tags
    expect_true(snap.telemetry.conservation.linear_momentum == ConservationTag::DiagnosticOnly,
                "kepler linear momentum diagnostic_only");
    expect_true(snap.telemetry.conservation.angular_momentum == ConservationTag::ConservedCheck,
                "kepler angular momentum conserved_check");
    expect_true(snap.telemetry.conservation.orbital_specific_energy == ConservationTag::ConservedCheck,
                "kepler specific energy conserved_check");
}

void test_vector2_eccentric_orbit() {
    ScenarioConfig cfg;
    cfg.central_body = earth_j2000();
    cfg.dry_mass_kg = 500.0;
    cfg.initial_position_m = {13300000.0, 0.0, 0.0};
    cfg.initial_velocity_m_s = {0.0, 6704.844296858263, 0.0};
    cfg.rk45.rtol = 1e-11;
    cfg.rk45.atol_pos_m = 1e-6;
    cfg.rk45.atol_vel_m_s = 1e-9;

    constexpr double kPeriod = 43175.10828214549;
    constexpr double kEps0 = -7492489.507518797;
    constexpr double kH0 = 89174429148.21490;

    SimulationRunner runner(cfg);

    // analytical state vector at m = pi/2 (wolfram + python verified)
    expect_true(runner.run_until(0.25 * kPeriod) == SimStatus::Completed, "ecc t/4 completed");
    auto snap = runner.snapshot();
    expect_vec_near(snap.telemetry.position_m, {-24874480.85037647, 20741107.60743508, 0.0},
                    1.0, "ecc t/4 position");
    expect_vec_near(snap.telemetry.velocity_m_s, {-2862.565529439801, -1198.081264410332, 0.0},
                    1e-3, "ecc t/4 velocity");

    // return to perigee at t = T
    expect_true(runner.run_until(kPeriod) == SimStatus::Completed, "ecc t completed");
    snap = runner.snapshot();
    expect_vec_near(snap.telemetry.position_m, cfg.initial_position_m, 1.0, "ecc t position");
    expect_vec_near(snap.telemetry.velocity_m_s, cfg.initial_velocity_m_s, 1e-3, "ecc t velocity");
    // compare specific angular momentum h = ||L|| / m against kH0
    const double h_specific = snap.telemetry.angular_momentum_kg_m2_s.norm() / snap.telemetry.total_mass_kg;
    expect_near((snap.telemetry.orbital_specific_energy_j_kg - kEps0) / kEps0, 0.0, 1e-9, "ecc eps conserved");
    expect_near((h_specific - kH0) / kH0, 0.0, 1e-9, "ecc h conserved");
}

void test_impact_and_bounds() {
    // sub-orbital straight drop impacts earth surface floor cleanly
    ScenarioConfig drop;
    drop.central_body = earth_j2000();
    drop.dry_mass_kg = 1000.0;
    drop.initial_position_m = {6500000.0, 0.0, 0.0};
    drop.initial_velocity_m_s = {0.0, 0.0, 0.0};
    SimulationRunner drop_runner(drop);
    expect_true(drop_runner.run_until(5000.0) == SimStatus::ImpactOrSingularity,
                "surface impact detected cleanly");

    // max_total_steps exhaustion aborts deterministically
    ScenarioConfig capped;
    capped.central_body = earth_j2000();
    capped.dry_mass_kg = 1000.0;
    capped.initial_position_m = {6778137.0, 0.0, 0.0};
    capped.initial_velocity_m_s = {0.0, 7668.558175407055, 0.0};
    capped.rk45.max_total_steps = 5;
    SimulationRunner capped_runner(capped);
    expect_true(capped_runner.run_until(5553.624271252228) == SimStatus::MaxStepsExceeded,
                "rk45 max_total_steps abort");

    // step size underflow aborts cleanly when h_min > step achievable at tight tol
    ScenarioConfig under;
    under.central_body = earth_j2000();
    under.dry_mass_kg = 1000.0;
    under.initial_position_m = {6778137.0, 0.0, 0.0};
    under.initial_velocity_m_s = {0.0, 7668.558175407055, 0.0};
    under.rk45.rtol = 1e-18;
    under.rk45.atol_pos_m = 1e-18;
    under.rk45.atol_vel_m_s = 1e-18;
    under.rk45.h_initial_s = 500.0;
    under.rk45.h_min_s = 400.0;
    under.rk45.h_max_s = 600.0;
    SimulationRunner under_runner(under);
    expect_true(under_runner.run_until(1000.0) == SimStatus::StepSizeUnderflow,
                "rk45 step size underflow abort");
}

} // namespace

int main() {
    test_vector1_leo_circular();
    test_vector2_eccentric_orbit();
    test_impact_and_bounds();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_kepler_orbit\n";
    return EXIT_SUCCESS;
}
