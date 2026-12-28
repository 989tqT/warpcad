#include "cad/assembly/spacecraft_assembly.hpp"
#include "core/units/si_units.hpp"
#include "physics/gravity/point_mass_gravity.hpp"
#include "simulation/rigid_body_runner.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

namespace {

using warpcad::cad::ComponentNode;
using warpcad::cad::SpacecraftAssembly;
using warpcad::cad::ThrusterMount;
using warpcad::math::Mat3;
using warpcad::math::Quat;
using warpcad::math::Vec3;
using warpcad::physics::ConservationTag;
using warpcad::physics::earth_j2000;
using warpcad::simulation::RigidBodyRunner;
using warpcad::simulation::RigidBodyScenarioConfig;
using warpcad::simulation::SimStatus;
namespace phys = warpcad::physics;
namespace u = warpcad::units;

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

void test_vector_b_off_axis_thruster_and_rotation() {
    // hull at (0, 0, 1) with i = diag(100, 200, 300), thruster at (0, 2, -3)
    // lever arm r_t - r_cm = (0, 2, -4), f_b = (100, 0, 0)
    ComponentNode hull;
    hull.id = "hull";
    hull.parent_from_local = {{0.0, 0.0, 1.0}, Quat::identity()};
    hull.dry_mass = {100.0, {}, Mat3::diagonal(100.0, 200.0, 300.0)};

    ThrusterMount th;
    th.name = "main";
    th.node_id = "hull";
    th.position_in_local = {0.0, 2.0, -4.0};  // structural (0, 2, -3)
    th.thrust_force_dir_in_local = {1.0, 0.0, 0.0};
    th.max_thrust_vac_n = 100.0;
    th.isp_vac_s = 300.0;

    SpacecraftAssembly asm_sc({hull}, {th});

    // rotate spacecraft 90 deg about +z so body +x maps to inertial +y
    RigidBodyScenarioConfig cfg;
    cfg.initial_q_bi = Quat::from_axis_angle({0.0, 0.0, 1.0}, 0.5 * u::kPi);
    cfg.thruster_max_thrust_vac_n = {100.0};
    cfg.thruster_burns.push_back({0, 0.0, 1.0, 1.0});

    RigidBodyRunner runner(asm_sc, cfg);
    const auto s0 = runner.snapshot();
    expect_true(s0.constant_mass_thrust_approx, "constant-mass thrust approx flagged");
    expect_vec_near(s0.net_force_b_n, {100.0, 0.0, 0.0}, 1e-12, "vector b body force");
    expect_vec_near(s0.net_force_i_n, {0.0, 100.0, 0.0}, 1e-12, "vector b rotated inertial force");
    expect_vec_near(s0.net_torque_b_n_m, {0.0, -400.0, -200.0}, 1e-12, "vector b torque");
    expect_vec_near(s0.angular_accel_b_rad_s2, {0.0, -2.0, -2.0 / 3.0}, 1e-12, "vector b alpha");
    expect_true(s0.telemetry.conservation.spin_angular_momentum_inertial == ConservationTag::DiagnosticOnly,
                "active burn tags spin L diagnostic_only");
    expect_true(s0.telemetry.conservation.linear_momentum == ConservationTag::DiagnosticOnly,
                "active burn tags linear momentum diagnostic_only");

    // immutable snapshot check: running runner does not alter s0
    expect_true(runner.run_until(0.5) == SimStatus::Completed, "vector b short burn completed");
    const auto s1 = runner.snapshot();
    expect_near(s0.telemetry.time_s, 0.0, 0.0, "snapshot immutability");
    expect_true(s1.telemetry.state.omega_b.y < -0.5, "negative pitch rate developed");
    expect_true(s1.telemetry.state.v_cm_i.y > 0.0, "inertial +y velocity developed");
    // structural datum offset reconstructed cleanly
    expect_vec_near(s1.structural_datum.position_i_m,
                    s1.telemetry.state.r_cm_i - s1.telemetry.state.q_bi.rotate(s1.com_in_s_m),
                    1e-12, "structural datum position match");
}

void test_vector_d_coupled_orbit_and_tumble() {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {500.0, {}, Mat3::diagonal(100.0, 200.0, 300.0)};
    SpacecraftAssembly asm_sc({hull});

    const double r0 = 6778137.0;
    const double v0 = 7668.558175407055;
    constexpr double kPeriod = 5553.624271252228;

    RigidBodyScenarioConfig cfg;
    cfg.central_body = earth_j2000();
    cfg.initial_r_cm_i_m = {r0, 0.0, 0.0};
    cfg.initial_v_cm_i_m_s = {0.0, v0, 0.0};
    cfg.initial_q_bi = Quat::from_axis_angle({1.0, 1.0, 0.0}, 0.4);
    cfg.initial_omega_b_rad_s = {0.3, 0.2, 0.5};
    cfg.rk45.rtol = 1e-12;
    cfg.rk45.atol_pos_m = 1e-6;
    cfg.rk45.atol_vel_m_s = 1e-9;
    cfg.rk45.atol_quat = 1e-13;
    cfg.rk45.atol_omega_rad_s = 1e-13;
    cfg.rk45.h_max_s = 20.0;

    RigidBodyRunner runner(asm_sc, cfg);
    const auto s0 = runner.snapshot();
    expect_true(!s0.constant_mass_thrust_approx, "torque-free orbit not constant-mass thrust approx");
    expect_true(s0.telemetry.conservation.orbital_specific_energy == ConservationTag::ConservedCheck,
                "vector d eps conserved_check");
    expect_true(s0.telemetry.conservation.orbital_angular_momentum == ConservationTag::ConservedCheck,
                "vector d orb h conserved_check");
    expect_true(s0.telemetry.conservation.spin_angular_momentum_inertial == ConservationTag::ConservedCheck,
                "vector d spin L conserved_check");
    expect_true(s0.telemetry.conservation.rotational_kinetic_energy == ConservationTag::ConservedCheck,
                "vector d T_rot conserved_check");

    expect_true(runner.run_until(kPeriod) == SimStatus::Completed, "vector d 1 orbit completed");
    const auto s1 = runner.snapshot();

    expect_vec_near(s1.telemetry.state.r_cm_i, cfg.initial_r_cm_i_m, 1.0, "vector d orbit closure r");
    expect_vec_near(s1.telemetry.state.v_cm_i, cfg.initial_v_cm_i_m_s, 1e-3, "vector d orbit closure v");

    const double eps_rel = std::abs((s1.telemetry.orbital_specific_energy_j_kg - s0.telemetry.orbital_specific_energy_j_kg) /
                                    s0.telemetry.orbital_specific_energy_j_kg);
    const double h_rel = (s1.telemetry.orbital_angular_momentum_i - s0.telemetry.orbital_angular_momentum_i).norm() /
                         s0.telemetry.orbital_angular_momentum_i.norm();
    const double t_rel = std::abs((s1.telemetry.rotational_kinetic_energy_j - s0.telemetry.rotational_kinetic_energy_j) /
                                  s0.telemetry.rotational_kinetic_energy_j);
    const double l_rel = (s1.telemetry.spin_angular_momentum_i - s0.telemetry.spin_angular_momentum_i).norm() /
                         s0.telemetry.spin_angular_momentum_i.norm();

    std::cout << "Vector D: eps_rel=" << eps_rel << " h_rel=" << h_rel
              << " T_rel=" << t_rel << " L_rel=" << l_rel
              << " max_q_drift=" << s1.telemetry.max_quat_norm_drift << "\n";
    expect_true(eps_rel <= 1e-9, "vector d eps conserved");
    expect_true(h_rel <= 1e-9, "vector d orb h conserved");
    expect_true(t_rel <= 1e-9, "vector d T_rot conserved");
    expect_true(l_rel <= 1e-9, "vector d spin L conserved");
    expect_true(s1.telemetry.max_quat_norm_drift <= 1e-9, "vector d quat norm drift");
}

void test_multiple_thrusters_pure_couple_and_failures() {
    // opposing thrusters at y = +1 and y = -1 pushing -x and +x => zero net force, pure +z torque
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {200.0, {}, Mat3::diagonal(50.0, 50.0, 100.0)};

    ThrusterMount t1{"rcs_p", "hull", {0.0, 1.0, 0.0}, {-1.0, 0.0, 0.0}, 25.0, 280.0};
    ThrusterMount t2{"rcs_n", "hull", {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}, 25.0, 280.0};
    SpacecraftAssembly asm_sc({hull}, {t1, t2});

    RigidBodyScenarioConfig cfg;
    cfg.thruster_max_thrust_vac_n = {25.0, 25.0};
    cfg.thruster_burns.push_back({0, 0.0, 10.0, 1.0});
    cfg.thruster_burns.push_back({1, 0.0, 10.0, 1.0});

    RigidBodyRunner runner(asm_sc, cfg);
    const auto s0 = runner.snapshot();
    // (0,1,0)x(-25,0,0) = (0,0,25); (0,-1,0)x(25,0,0) = (0,0,25) => total = (0,0,50) N*m
    expect_vec_near(s0.net_force_b_n, {0.0, 0.0, 0.0}, 1e-12, "pure couple zero net force");
    expect_vec_near(s0.net_torque_b_n_m, {0.0, 0.0, 50.0}, 1e-12, "pure couple torque = +50z");

    expect_true(runner.run_until(10.0) == SimStatus::Completed, "pure couple burn completed");
    const auto s1 = runner.snapshot();
    // alpha_z = 50/100 = 0.5 rad/s^2 => omega_z(10) = 5.0 rad/s, com does not move
    expect_vec_near(s1.telemetry.state.r_cm_i, {0.0, 0.0, 0.0}, 1e-12, "pure couple zero drift");
    expect_vec_near(s1.telemetry.state.omega_b, {0.0, 0.0, 5.0}, 1e-9, "pure couple omega_z = 5");

    // failure handling checks
    bool threw_mismatch = false;
    try {
        RigidBodyScenarioConfig bad;
        bad.thruster_max_thrust_vac_n = {25.0};  // wrong count
        RigidBodyRunner r(asm_sc, bad);
        (void)r;
    } catch (const std::invalid_argument&) {
        threw_mismatch = true;
    }
    expect_true(threw_mismatch, "reject thruster count mismatch");

    // impact detection in coupled runner (omit override to use authoritative Mount values)
    RigidBodyScenarioConfig drop;
    drop.central_body = earth_j2000();
    drop.initial_r_cm_i_m = {6500000.0, 0.0, 0.0};
    RigidBodyRunner drop_runner(asm_sc, drop);
    expect_true(drop_runner.run_until(5000.0) == SimStatus::ImpactOrSingularity,
                "coupled runner detects surface impact");

    // overflow check in augmented state total_propellant_mass_kg
    phys::AugmentedState big;
    big.tank_masses_kg = {1e308, 1e308};
    bool threw_ovf = false;
    try {
        (void)big.total_propellant_mass_kg();
    } catch (const std::overflow_error&) {
        threw_ovf = true;
    }
    expect_true(threw_ovf, "total_propellant_mass_kg rejects overflow");
}

} // namespace

int main() {
    test_vector_b_off_axis_thruster_and_rotation();
    test_vector_d_coupled_orbit_and_tumble();
    test_multiple_thrusters_pure_couple_and_failures();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_rigid_body_coupled\n";
    return EXIT_SUCCESS;
}
