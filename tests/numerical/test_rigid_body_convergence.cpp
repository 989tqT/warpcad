#include "physics/dynamics/rigid_body_state.hpp"
#include "physics/integrators/rigid_body_rk45.hpp"

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {

using warpcad::math::Mat3;
using warpcad::math::Quat;
using warpcad::math::Vec3;
namespace phys = warpcad::physics;

int g_failures = 0;

void expect_true(bool cond, const char* label) {
    if (!cond) {
        std::cerr << "FAIL [" << label << "]\n";
        ++g_failures;
    }
}

void test_rigid_body_rk45_tolerance_and_bounds() {
    const Mat3 i_cm = Mat3::diagonal(100.0, 200.0, 300.0);
    phys::AugmentedState y0;
    y0.q_bi = Quat::identity();
    y0.omega_b = {0.3, 0.2, 0.5};
    y0.tank_masses_kg = {100.0, 50.0};

    const double t0_rot = phys::rotational_kinetic_energy_j(i_cm, y0.omega_b);
    const Vec3 l0_i = phys::spin_angular_momentum_inertial(y0.q_bi, i_cm, y0.omega_b);

    const std::array<double, 3> rtols{1e-6, 1e-8, 1e-11};
    std::array<double, 3> l_errs{};
    std::array<std::size_t, 3> steps{};

    for (std::size_t i = 0; i < rtols.size(); ++i) {
        phys::RigidBodyRk45Config cfg;
        cfg.rtol = rtols[i];
        cfg.atol_quat = std::min(1e-12, rtols[i] * 0.1);
        cfg.atol_omega_rad_s = std::min(1e-12, rtols[i] * 0.1);
        cfg.h_max_s = 10.0;

        const auto res = phys::integrate_torque_free_rigid_body(0.0, 40.0, y0, i_cm, cfg);
        expect_true(res.status == phys::IntegratorStatus::Ok, "rk45 tumble completed");
        const Vec3 l1_i = phys::spin_angular_momentum_inertial(res.state.q_bi, i_cm, res.state.omega_b);
        const double t1_rot = phys::rotational_kinetic_energy_j(i_cm, res.state.omega_b);
        l_errs[i] = (l1_i - l0_i).norm() / l0_i.norm();
        steps[i] = res.accepted_steps;
        std::cout << "RB-RK45 rtol=" << rtols[i]
                  << " dL_rel=" << l_errs[i]
                  << " dT_rel=" << std::abs(t1_rot - t0_rot) / t0_rot
                  << " accepted=" << res.accepted_steps
                  << " rejected=" << res.rejected_steps << "\n";
    }

    expect_true(l_errs[1] < l_errs[0] && l_errs[2] < l_errs[1], "rb rk45 error shrinks monotonically");
    expect_true(steps[1] > steps[0] && steps[2] > steps[1], "rb rk45 accepted steps grow monotonically");

    // max_total_steps exhaustion aborts cleanly
    phys::RigidBodyRk45Config capped;
    capped.max_total_steps = 3;
    const auto cap_res = phys::integrate_torque_free_rigid_body(0.0, 40.0, y0, i_cm, capped);
    expect_true(cap_res.status == phys::IntegratorStatus::MaxStepsExceeded, "rb rk45 max_total_steps abort");

    // rejected-step bound exhaustion aborts cleanly
    phys::RigidBodyRk45Config rej;
    rej.rtol = 1e-13;
    rej.h_initial_s = 10.0;
    rej.h_min_s = 1e-9;
    rej.max_rejected_per_step = 1;
    const auto rej_res = phys::integrate_torque_free_rigid_body(0.0, 40.0, y0, i_cm, rej);
    expect_true(rej_res.status == phys::IntegratorStatus::StepSizeUnderflow, "rb rk45 max_rejected abort");
    expect_true(rej_res.rejected_steps >= 2, "rb rk45 rejected_steps recorded");
}

} // namespace

int main() {
    test_rigid_body_rk45_tolerance_and_bounds();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_rigid_body_convergence\n";
    return EXIT_SUCCESS;
}
