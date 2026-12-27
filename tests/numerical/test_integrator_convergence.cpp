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

} // namespace

int main() {
    test_vector5_rk4_order_four_convergence();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_integrator_convergence\n";
    return EXIT_SUCCESS;
}
