#include "simulation/simulation_runner.hpp"

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {

using warpcad::math::Vec3;
using warpcad::physics::earth_j2000;
using warpcad::simulation::IntegratorKind;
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

void test_vector5_rk4_order_four_convergence() {
    const Vec3 r0{6778137.0, 0.0, 0.0};
    const Vec3 v0{0.0, 7668.558175407055, 0.0};
    constexpr double kPeriod = 5553.624271252228;

    const std::array<double, 4> dts{20.0, 10.0, 5.0, 2.5};
    std::array<double, 4> errs{};

    for (std::size_t i = 0; i < dts.size(); ++i) {
        ScenarioConfig cfg;
        cfg.central_body = earth_j2000();
        cfg.dry_mass_kg = 1000.0;
        cfg.initial_position_m = r0;
        cfg.initial_velocity_m_s = v0;
        cfg.integrator = IntegratorKind::Rk4;
        cfg.rk4_step_s = dts[i];

        SimulationRunner runner(cfg);
        expect_true(runner.run_until(kPeriod) == SimStatus::Completed, "rk4 orbit completed");
        errs[i] = (runner.snapshot().telemetry.position_m - r0).norm();
    }

    for (std::size_t i = 0; i + 1 < dts.size(); ++i) {
        const double ratio = errs[i] / errs[i + 1];
        std::cout << "RK4 dt=" << dts[i] << " -> " << dts[i + 1]
                  << " err=" << errs[i] << " -> " << errs[i + 1]
                  << " ratio=" << ratio << "\n";
        expect_true(ratio >= 14.5 && ratio <= 17.5, "rk4 error ratio ~16 (4th order)");
    }

    // verify rk4 max_steps bound triggers cleanly
    ScenarioConfig capped;
    capped.central_body = earth_j2000();
    capped.dry_mass_kg = 1000.0;
    capped.initial_position_m = r0;
    capped.initial_velocity_m_s = v0;
    capped.integrator = IntegratorKind::Rk4;
    capped.rk4_step_s = 10.0;
    capped.rk4_max_steps = 5;
    SimulationRunner r(capped);
    expect_true(r.run_until(1000.0) == SimStatus::MaxStepsExceeded, "rk4 max_steps abort");
}

void test_rk45_tolerance_sensitivity_and_reject_bound() {
    // eccentric orbit (e = 0.5) stresses adaptive step control across perigee/apogee
    const Vec3 r0{13300000.0, 0.0, 0.0};
    const Vec3 v0{0.0, 6704.844296858263, 0.0};
    constexpr double kPeriod = 43175.10828214549;

    const std::array<double, 3> rtols{1e-7, 1e-9, 1e-11};
    std::array<double, 3> errs{};
    std::array<std::size_t, 3> steps{};

    for (std::size_t i = 0; i < rtols.size(); ++i) {
        ScenarioConfig cfg;
        cfg.central_body = earth_j2000();
        cfg.dry_mass_kg = 500.0;
        cfg.initial_position_m = r0;
        cfg.initial_velocity_m_s = v0;
        cfg.integrator = IntegratorKind::Rk45;
        cfg.rk45.rtol = rtols[i];
        cfg.rk45.atol_pos_m = 1e-6;
        cfg.rk45.atol_vel_m_s = 1e-9;

        SimulationRunner runner(cfg);
        expect_true(runner.run_until(kPeriod) == SimStatus::Completed, "rk45 ecc completed");
        const auto snap = runner.snapshot();
        errs[i] = (snap.telemetry.position_m - r0).norm();
        steps[i] = snap.accepted_steps;
        std::cout << "RK45 rtol=" << rtols[i] << " pos_err=" << errs[i]
                  << " accepted=" << snap.accepted_steps
                  << " rejected=" << snap.rejected_steps << "\n";
    }

    expect_true(errs[1] < errs[0] && errs[2] < errs[1], "rk45 error decreases monotonically with rtol");
    expect_true(steps[1] > steps[0] && steps[2] > steps[1], "rk45 accepted steps grow as rtol tightens");

    // rejected-step bound aborts cleanly when max_rejected_per_step is exhausted
    ScenarioConfig rej;
    rej.central_body = earth_j2000();
    rej.dry_mass_kg = 500.0;
    rej.initial_position_m = r0;
    rej.initial_velocity_m_s = v0;
    rej.integrator = IntegratorKind::Rk45;
    rej.rk45.rtol = 1e-13;
    rej.rk45.h_initial_s = 600.0;
    rej.rk45.h_min_s = 1e-9;
    rej.rk45.max_rejected_per_step = 1;
    SimulationRunner rej_runner(rej);
    const auto st = rej_runner.run_until(kPeriod);
    const auto rsnap = rej_runner.snapshot();
    expect_true(st == SimStatus::StepSizeUnderflow, "rk45 max_rejected_per_step abort");
    expect_true(rsnap.rejected_steps >= 2, "rk45 rejected_steps recorded");
    std::cout << "RK45 reject-bound: accepted=" << rsnap.accepted_steps
              << " rejected=" << rsnap.rejected_steps << "\n";
}

} // namespace

int main() {
    test_vector5_rk4_order_four_convergence();
    test_rk45_tolerance_sensitivity_and_reject_bound();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_integrator_convergence\n";
    return EXIT_SUCCESS;
}
