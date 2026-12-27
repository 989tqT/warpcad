#include "physics/dynamics/rigid_body_state.hpp"
#include "physics/integrators/rigid_body_rk45.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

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

void test_vector_a_axisymmetric_precession() {
    const Mat3 i_cm = Mat3::diagonal(200.0, 200.0, 100.0);
    phys::AugmentedState y0;
    y0.r_cm_i = {100.0, -200.0, 300.0};
    y0.v_cm_i = {2.5, -1.0, 0.5};
    y0.q_bi = Quat::identity();
    y0.omega_b = {0.1, 0.0, 1.0};
    y0.tank_masses_kg = {150.0, 75.0};

    phys::RigidBodyRk45Config cfg;
    cfg.rtol = 1e-11;
    cfg.atol_quat = 1e-12;
    cfg.atol_omega_rad_s = 1e-12;

    const double t_end = 10.0;
    const auto res = phys::integrate_torque_free_rigid_body(0.0, t_end, y0, i_cm, cfg);
    expect_true(res.status == phys::IntegratorStatus::Ok, "vector a status ok");
    expect_true(res.state.dimension() == 15, "augmented dimension 13 + 2");

    // wolfram + python verified exact values at t = 10 s
    const Vec3 omega_exact{0.028366218546323, 0.095892427466314, 1.0};
    expect_vec_near(res.state.omega_b, omega_exact, 1e-9, "vector a exact omega(10)");

    // inertial translation stays strictly linear and uncoupled
    expect_vec_near(res.state.r_cm_i, y0.r_cm_i + y0.v_cm_i * t_end, 1e-10, "vector a linear position");
    expect_vec_near(res.state.v_cm_i, y0.v_cm_i, 1e-13, "vector a constant velocity");

    // tank masses stay constant in phase 2b
    expect_near(res.state.tank_masses_kg[0], 150.0, 0.0, "tank 0 constant");
    expect_near(res.state.tank_masses_kg[1], 75.0, 0.0, "tank 1 constant");

    // conservation of rotational kinetic energy and inertial spin angular momentum vector
    const double t0_rot = phys::rotational_kinetic_energy_j(i_cm, y0.omega_b);
    const double t1_rot = phys::rotational_kinetic_energy_j(i_cm, res.state.omega_b);
    const Vec3 l0_i = phys::spin_angular_momentum_inertial(y0.q_bi, i_cm, y0.omega_b);
    const Vec3 l1_i = phys::spin_angular_momentum_inertial(res.state.q_bi, i_cm, res.state.omega_b);

    expect_near(t0_rot, 51.0, 1e-12, "vector a initial T_rot");
    expect_near(l0_i.norm(), 101.9803902718557, 1e-12, "vector a initial |L_I|");
    expect_true(std::abs(t1_rot - t0_rot) / t0_rot <= 1e-10, "vector a T_rot conserved");
    expect_true((l1_i - l0_i).norm() / l0_i.norm() <= 1e-10, "vector a L_I vector conserved");

    // quaternion norm drift bounded and final q is unit
    expect_true(res.state.q_bi.is_unit(1e-12), "vector a final q unit");
    expect_true(res.max_quat_norm_drift <= 1e-9, "vector a max quat norm drift");
    std::cout << "Vector A: max_q_drift=" << res.max_quat_norm_drift
              << " dT_rel=" << std::abs(t1_rot - t0_rot) / t0_rot
              << " dL_rel=" << (l1_i - l0_i).norm() / l0_i.norm() << "\n";
}

void test_asymmetric_tumble_and_double_cover() {
    const Mat3 i_cm = Mat3::diagonal(100.0, 200.0, 300.0);
    phys::AugmentedState y_pos;
    y_pos.q_bi = Quat::from_axis_angle({1.0, -2.0, 3.0}, 0.8);
    y_pos.omega_b = {0.3, 0.2, 0.5};
    y_pos.tank_masses_kg = {10.0};

    phys::AugmentedState y_neg = y_pos;
    y_neg.q_bi = {-y_pos.q_bi.w, -y_pos.q_bi.x, -y_pos.q_bi.y, -y_pos.q_bi.z};

    phys::RigidBodyRk45Config cfg;
    cfg.rtol = 1e-11;
    cfg.atol_quat = 1e-12;
    cfg.atol_omega_rad_s = 1e-12;

    const auto r_pos = phys::integrate_torque_free_rigid_body(0.0, 25.0, y_pos, i_cm, cfg);
    const auto r_neg = phys::integrate_torque_free_rigid_body(0.0, 25.0, y_neg, i_cm, cfg);
    expect_true(r_pos.status == phys::IntegratorStatus::Ok && r_neg.status == phys::IntegratorStatus::Ok,
                "asymmetric tumble ok");

    // double cover: q and -q evolve to identical physical attitude and omega
    expect_near(r_pos.state.q_bi.angular_error_rad(r_neg.state.q_bi), 0.0, 1e-10, "double cover attitude match");
    expect_vec_near(r_pos.state.omega_b, r_neg.state.omega_b, 1e-10, "double cover omega match");

    const double t0 = phys::rotational_kinetic_energy_j(i_cm, y_pos.omega_b);
    const double t1 = phys::rotational_kinetic_energy_j(i_cm, r_pos.state.omega_b);
    const Vec3 l0 = phys::spin_angular_momentum_inertial(y_pos.q_bi, i_cm, y_pos.omega_b);
    const Vec3 l1 = phys::spin_angular_momentum_inertial(r_pos.state.q_bi, i_cm, r_pos.state.omega_b);
    expect_true(std::abs(t1 - t0) / t0 <= 1e-10, "asymmetric T_rot conserved");
    expect_true((l1 - l0).norm() / l0.norm() <= 1e-10, "asymmetric L_I vector conserved");
}

void test_dynamic_tank_dimensions_and_validation() {
    const Mat3 i_ok = Mat3::diagonal(10.0, 20.0, 25.0);
    for (std::size_t n : {std::size_t{0}, std::size_t{1}, std::size_t{3}}) {
        phys::AugmentedState y;
        y.omega_b = {0.1, 0.2, 0.3};
        y.tank_masses_kg.assign(n, 42.0);
        const auto res = phys::integrate_torque_free_rigid_body(0.0, 2.0, y, i_ok);
        expect_true(res.status == phys::IntegratorStatus::Ok, "dynamic n_tanks ok");
        expect_true(res.state.dimension() == 13 + n, "dynamic dimension matches 13 + n");
        for (double m : res.state.tank_masses_kg) {
            expect_near(m, 42.0, 0.0, "dynamic tank mass preserved");
        }
    }

    const double nan = std::numeric_limits<double>::quiet_NaN();
    phys::AugmentedState y_valid;

    // invalid inertia rejected (singular, non-symmetric, negative, triangle violation)
    expect_true(phys::integrate_torque_free_rigid_body(0.0, 1.0, y_valid, Mat3::zero()).status ==
                phys::IntegratorStatus::InvalidConfig, "reject zero inertia");
    Mat3 non_sym = i_ok; non_sym(0, 1) = 2.0;
    expect_true(phys::integrate_torque_free_rigid_body(0.0, 1.0, y_valid, non_sym).status ==
                phys::IntegratorStatus::InvalidConfig, "reject non-symmetric inertia");
    expect_true(phys::integrate_torque_free_rigid_body(0.0, 1.0, y_valid, Mat3::diagonal(-1.0, 10.0, 10.0)).status ==
                phys::IntegratorStatus::InvalidConfig, "reject negative inertia");
    expect_true(phys::integrate_torque_free_rigid_body(0.0, 1.0, y_valid, Mat3::diagonal(1.0, 1.0, 100.0)).status ==
                phys::IntegratorStatus::InvalidConfig, "reject triangle-violating inertia");

    // invalid quaternion and state rejected
    phys::AugmentedState y_bad_q; y_bad_q.q_bi = {2.0, 0.0, 0.0, 0.0};
    expect_true(phys::integrate_torque_free_rigid_body(0.0, 1.0, y_bad_q, i_ok).status ==
                phys::IntegratorStatus::InvalidConfig, "reject non-unit quaternion");
    phys::AugmentedState y_zero_q; y_zero_q.q_bi = {0.0, 0.0, 0.0, 0.0};
    expect_true(phys::integrate_torque_free_rigid_body(0.0, 1.0, y_zero_q, i_ok).status ==
                phys::IntegratorStatus::InvalidConfig, "reject zero quaternion");
    phys::AugmentedState y_nan_w; y_nan_w.omega_b = {nan, 0.0, 0.0};
    expect_true(phys::integrate_torque_free_rigid_body(0.0, 1.0, y_nan_w, i_ok).status ==
                phys::IntegratorStatus::InvalidConfig, "reject nan omega");
    phys::AugmentedState y_neg_tank; y_neg_tank.tank_masses_kg = {-5.0};
    expect_true(phys::integrate_torque_free_rigid_body(0.0, 1.0, y_neg_tank, i_ok).status ==
                phys::IntegratorStatus::InvalidConfig, "reject negative tank mass");
}

} // namespace

int main() {
    test_vector_a_axisymmetric_precession();
    test_asymmetric_tumble_and_double_cover();
    test_dynamic_tank_dimensions_and_validation();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_rigid_body_6dof\n";
    return EXIT_SUCCESS;
}
