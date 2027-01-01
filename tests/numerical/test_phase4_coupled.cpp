#include "cad/assembly/spacecraft_assembly.hpp"
#include "core/units/si_units.hpp"
#include "simulation/actuated_6dof_runner.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

using warpcad::cad::ComponentNode;
using warpcad::cad::SpacecraftAssembly;
using warpcad::cad::TankDistributionModel;
using warpcad::cad::TankSpec;
using warpcad::cad::ThrusterMount;
using warpcad::math::Mat3;
using warpcad::math::Quat;
using warpcad::math::Vec3;
using warpcad::physics::ConservationTag;
using warpcad::physics::DesiredRateFrame;
using warpcad::physics::RcsThrusterSpec;
using warpcad::physics::ReactionWheelSpec;
using warpcad::physics::mass_flow_rate_kg_s;
using warpcad::simulation::Actuated6DofConfig;
using warpcad::simulation::Actuated6DofRunner;
using warpcad::simulation::ActuatedRotationalMode;
using warpcad::simulation::AttitudeControlMode;
using warpcad::simulation::SimStatus;
using warpcad::simulation::compute_assembly_inertia_rate_cm_b;
namespace phys = warpcad::physics;

constexpr double kEarthDe440Mu = 3.98600435507e14;
constexpr double kEarthEqRadius = 6378137.0;

int g_failures = 0;

void expect_true(bool cond, const char* label) {
    if (!cond) {
        std::cerr << "FAIL [" << label << "]\n";
        ++g_failures;
    }
}

void expect_near(double actual, double expected, double abs_tol, const char* label) {
    if (!std::isfinite(actual) || !std::isfinite(expected) || std::abs(actual - expected) > abs_tol) {
        std::cerr << "FAIL [" << label << "]: got " << actual << ", expected " << expected
                  << " (diff=" << std::abs(actual - expected) << " > " << abs_tol << ")\n";
        ++g_failures;
    }
}

void expect_rel_near(double actual, double expected, double rel_tol, const char* label) {
    if (!std::isfinite(actual) || !std::isfinite(expected)) {
        std::cerr << "FAIL [" << label << "]: non-finite\n";
        ++g_failures;
        return;
    }
    if (expected == 0.0) {
        expect_near(actual, 0.0, rel_tol, label);
        return;
    }
    const double rel = std::abs(actual / expected - 1.0);
    if (!std::isfinite(rel) || rel > rel_tol) {
        std::cerr << "FAIL [" << label << "]: got " << actual << ", expected " << expected
                  << " (rel_err=" << rel << " > " << rel_tol << ")\n";
        ++g_failures;
    }
}

void expect_vec_near(const Vec3& actual, const Vec3& expected, double abs_tol, const char* label) {
    const double err = (actual - expected).norm();
    if (!std::isfinite(err) || err > abs_tol) {
        std::cerr << "FAIL [" << label << "]: err=" << err << " > " << abs_tol << "\n";
        ++g_failures;
    }
}

void expect_mat_near(const Mat3& actual, const Mat3& expected, double abs_tol, const char* label) {
    if (!actual.is_finite() || !expected.is_finite()) {
        std::cerr << "FAIL [" << label << "]: non-finite matrix\n";
        ++g_failures;
        return;
    }
    double max_err = 0.0;
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            max_err = std::max(max_err, std::abs(actual(r, c) - expected(r, c)));
        }
    }
    if (!std::isfinite(max_err) || max_err > abs_tol) {
        std::cerr << "FAIL [" << label << "]: max_err=" << max_err << " > " << abs_tol << "\n";
        ++g_failures;
    }
}

bool run_checked(Actuated6DofRunner& runner, double target_t_s, const char* label) {
    const SimStatus st = runner.run_until(target_t_s);
    if (st != SimStatus::Completed) {
        const auto snap = runner.snapshot();
        std::cerr << "FAIL [" << label << "]: status=" << static_cast<int>(st)
                  << " error=" << snap.error
                  << " time=" << snap.time_s
                  << " accepted=" << snap.accepted_steps
                  << " rejected=" << snap.rejected_steps << '\n';
        ++g_failures;
        return false;
    }
    return true;
}

std::vector<ReactionWheelSpec> make_triad_rwa(double max_tau, double h_abs_max) {
    return {
        ReactionWheelSpec::symmetric("rw_x", {1.0, 0.0, 0.0}, max_tau, h_abs_max),
        ReactionWheelSpec::symmetric("rw_y", {0.0, 1.0, 0.0}, max_tau, h_abs_max),
        ReactionWheelSpec::symmetric("rw_z", {0.0, 0.0, 1.0}, max_tau, h_abs_max),
    };
}

// simple rigid bus with optional axial_settled or lumped tank
SpacecraftAssembly make_bus_with_single_tank(const Mat3& dry_inertia,
                                             double dry_mass_kg,
                                             TankDistributionModel dist,
                                             double full_prop_kg,
                                             double tank_r_m,
                                             double tank_l_m,
                                             const Vec3& tank_pos_s,
                                             const Vec3& nozzle_pos_s,
                                             const Vec3& thrust_dir_s,
                                             double max_thrust_n,
                                             double isp_s) {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {dry_mass_kg, {}, dry_inertia};

    ComponentNode tank;
    tank.id = "tank0";
    tank.parent_id = "hull";
    tank.parent_from_local = {tank_pos_s, Quat::identity()};
    tank.dry_mass = phys::point_mass(0.0, {});
    tank.tank = TankSpec{"T0", dist, full_prop_kg, tank_r_m, tank_l_m};

    ThrusterMount eng{"main", "hull", nozzle_pos_s, thrust_dir_s, max_thrust_n, isp_s, 0};
    return SpacecraftAssembly({hull, tank}, {eng});
}

// orthogonal 3-axis opposing rcs thruster triad around origin in f_s
std::vector<RcsThrusterSpec> make_orthogonal_rcs(double f_max_n, double isp_s, double arm_m,
                                                 std::size_t tank_idx = 0) {
    return {
        {"rcs_xp", {0.0, 0.0, arm_m}, {0.0, -1.0, 0.0}, f_max_n, isp_s, tank_idx},
        {"rcs_xn", {0.0, 0.0, arm_m}, {0.0, 1.0, 0.0}, f_max_n, isp_s, tank_idx},
        {"rcs_yp", {0.0, 0.0, arm_m}, {1.0, 0.0, 0.0}, f_max_n, isp_s, tank_idx},
        {"rcs_yn", {0.0, 0.0, arm_m}, {-1.0, 0.0, 0.0}, f_max_n, isp_s, tank_idx},
        {"rcs_zp", {arm_m, 0.0, 0.0}, {0.0, 1.0, 0.0}, f_max_n, isp_s, tank_idx},
        {"rcs_zn", {arm_m, 0.0, 0.0}, {0.0, -1.0, 0.0}, f_max_n, isp_s, tank_idx},
    };
}

double lyapunov_energy(const Vec3& kp, const Quat& q_des, const Quat& q_bi,
                       const Mat3& i_cm, const Vec3& omega_b) {
    const Quat q_err = (q_des.conjugate() * q_bi).normalized();
    const double abs_w = std::min(1.0, std::abs(q_err.w));
    return 2.0 * kp.x * (1.0 - abs_w) + 0.5 * omega_b.dot(i_cm * omega_b);
}

void test_state_dimension_and_determinism() {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {300.0, {}, Mat3::diagonal(180.0, 220.0, 260.0)};
    ComponentNode t0;
    t0.id = "t0";
    t0.parent_id = "hull";
    t0.parent_from_local = {{0.8, 0.0, 0.0}, Quat::identity()};
    t0.dry_mass = phys::point_mass(10.0, {});
    t0.tank = TankSpec{"A", TankDistributionModel::FixedCentroidLumped, 50.0, 0.4, 0.8};
    ComponentNode t1;
    t1.id = "t1";
    t1.parent_id = "hull";
    t1.parent_from_local = {{-0.8, 0.0, 0.0}, Quat::identity()};
    t1.dry_mass = phys::point_mass(10.0, {});
    t1.tank = TankSpec{"B", TankDistributionModel::FixedCentroidLumped, 50.0, 0.4, 0.8};
    ThrusterMount e0{"e0", "t0", {}, {1.0, 0.0, 0.0}, 100.0, 300.0, 0};
    ThrusterMount e1{"e1", "t1", {}, {1.0, 0.0, 0.0}, 100.0, 300.0, 1};
    SpacecraftAssembly sc({hull, t0, t1}, {e0, e1});

    Actuated6DofConfig cfg;
    cfg.central_body = phys::earth_j2000();
    cfg.rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
    cfg.initial_r_cm_i_m = {7.0e6, 0.0, 0.0};
    cfg.initial_v_cm_i_m_s = {0.0, std::sqrt(cfg.central_body.mu_m3_s2 / 7.0e6), 0.0};
    cfg.initial_q_bi = Quat::from_axis_angle({0.2, 0.5, -0.3}, 0.7);
    cfg.initial_omega_b_rad_s = {0.05, -0.04, 0.03};
    cfg.initial_tank_masses_kg = {25.0, 20.0};
    cfg.tank_node_ids = {"t0", "t1"};
    cfg.reaction_wheels = make_triad_rwa(0.5, 20.0);
    cfg.initial_wheel_momenta_n_m_s = {1.0, -2.0, 0.5};
    cfg.attitude_mode = AttitudeControlMode::PdToReactionWheels;
    cfg.pd_controller.gains = {{2.0, 2.0, 2.0}, {12.0, 12.0, 12.0}, 0.5};
    cfg.thruster_burns.push_back({0, 0.0, 3.0, 1.0});
    cfg.thruster_burns.push_back({1, 0.0, 3.0, 0.5});

    Actuated6DofRunner r1(sc, cfg);
    Actuated6DofRunner r2(sc, cfg);
    run_checked(r1, 5.0, "determinism run 1");
    run_checked(r2, 5.0, "determinism run 2");

    const auto s1 = r1.snapshot();
    const auto s2 = r2.snapshot();
    expect_true(s1.state.dimension() == 13 + 2 + 3, "state dim 13 + n_tanks + n_wheels");
    expect_true(s1.max_quat_norm_drift < 1e-9, "quat norm drift bounded");
    expect_near(s1.state.q_bi.norm(), 1.0, 1e-12, "final quat normalized");
    expect_true(s1.state.has_non_negative_tanks(), "tanks non-negative");
    expect_true(phys::wheels_within_bounds(cfg.reaction_wheels, s1.state.wheel_momenta_n_m_s),
                "wheels within bounds");
    expect_vec_near(s1.state.r_cm_i, s2.state.r_cm_i, 0.0, "determinism r");
    expect_vec_near(s1.state.v_cm_i, s2.state.v_cm_i, 0.0, "determinism v");
    expect_near(s1.state.q_bi.w, s2.state.q_bi.w, 0.0, "determinism q.w");
    expect_vec_near(s1.state.omega_b, s2.state.omega_b, 0.0, "determinism omega");
    expect_true(s1.accepted_steps == s2.accepted_steps, "determinism step count");
}

void test_torque_free_constant_inertia_rwa() {
    // vector 4b non-collinear gyroscopic coupling + static central orbit
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {500.0, {}, Mat3::diagonal(200.0, 300.0, 400.0)};
    SpacecraftAssembly sc({hull}, {});

    const double r0 = 7.0e6;
    const double v0 = std::sqrt(phys::earth_j2000().mu_m3_s2 / r0);

    Actuated6DofConfig cfg;
    cfg.central_body = phys::earth_j2000();
    cfg.rotational_mode = ActuatedRotationalMode::ConstantInertia;
    cfg.initial_r_cm_i_m = {r0, 0.0, 0.0};
    cfg.initial_v_cm_i_m_s = {0.0, v0, 0.0};
    cfg.initial_q_bi = Quat::identity();
    cfg.initial_omega_b_rad_s = {0.1, 0.0, 0.0};
    cfg.reaction_wheels = make_triad_rwa(1.0, 50.0);
    cfg.initial_wheel_momenta_n_m_s = {0.0, 0.0, 5.0};
    cfg.rk45.rtol = 1e-11;

    Actuated6DofRunner runner(sc, cfg);
    const auto s0 = runner.snapshot();
    expect_true(s0.conservation.spin_angular_momentum_i == ConservationTag::ConservedCheck,
                "tf rwa spin L conserved tag");
    expect_true(s0.conservation.orbital_specific_energy == ConservationTag::ConservedCheck,
                "tf rwa orb E conserved tag");
    expect_true(s0.conservation.orbital_angular_momentum == ConservationTag::ConservedCheck,
                "tf rwa orb L conserved tag");
    expect_true(s0.conservation.linear_momentum == ConservationTag::DiagnosticOnly,
                "tf rwa linear P diagnostic tag");
    expect_true(s0.conservation.rotational_kinetic_energy == ConservationTag::DiagnosticOnly,
                "tf rwa T_rot diagnostic tag");
    expect_true(s0.conservation.total_mechanical_energy == ConservationTag::DiagnosticOnly,
                "tf rwa E_tot diagnostic tag");

    // vector 4b: omega_dot(0) = (0, 5.0 * 0.1 / 300, 0)
    expect_vec_near(s0.omega_dot_b_rad_s2, {0.0, 5.0 * 0.1 / 300.0, 0.0}, 1e-15,
                    "vector 4b gyroscopic omega_dot(0)");

    run_checked(runner, 120.0, "tf rwa 120s run");
    const auto s1 = runner.snapshot();
    const double dl_rel = (s1.spin_angular_momentum_i - s0.spin_angular_momentum_i).norm() /
                          s0.spin_angular_momentum_i.norm();
    const double de_orb_rel = std::abs(s1.orbital_specific_energy_j_kg -
                                       s0.orbital_specific_energy_j_kg) /
                              std::abs(s0.orbital_specific_energy_j_kg);
    expect_true(std::isfinite(dl_rel) && dl_rel <= 1e-10, "tf rwa dL_sys_rel <= 1e-10");
    expect_true(std::isfinite(de_orb_rel) && de_orb_rel <= 1e-10, "tf rwa dE_orb_rel <= 1e-10");
    expect_true(std::abs(s1.state.omega_b.y) > 1e-3, "gyroscopic coupling excites y-axis spin");
    expect_vec_near(s1.spin_angular_momentum_i - s1.bus_spin_angular_momentum_i,
                    s1.state.q_bi.rotate({0.0, 0.0, 5.0}), 1e-12,
                    "sys L equals bus L plus rotated wheel H_w");

    // vector 4b constant motor torque exchange: i_z=400, tau_rw_z=+0.2 for 10s
    ComponentNode hull_ex;
    hull_ex.id = "hull_ex";
    hull_ex.dry_mass = {400.0, {}, Mat3::diagonal(200.0, 300.0, 400.0)};
    SpacecraftAssembly sc_ex({hull_ex}, {});
    Actuated6DofConfig cfg_ex;
    cfg_ex.rotational_mode = ActuatedRotationalMode::ConstantInertia;
    cfg_ex.reaction_wheels = {ReactionWheelSpec::symmetric("rw_z", {0.0, 0.0, 1.0}, 1.0, 50.0)};
    cfg_ex.initial_wheel_momenta_n_m_s = {0.0};
    cfg_ex.open_loop_wheel_torques_n_m = {0.2};
    cfg_ex.rk45.rtol = 1e-11;

    Actuated6DofRunner r_ex(sc_ex, cfg_ex);
    run_checked(r_ex, 10.0, "vector 4b wheel exchange 10s");
    const auto se = r_ex.snapshot();
    expect_rel_near(se.state.omega_b.z, 0.005, 1e-11, "vector 4b omega_z(10)");
    expect_rel_near(se.state.wheel_momenta_n_m_s[0], -2.0, 1e-11, "vector 4b h_w_z(10)");
    expect_near(se.spin_angular_momentum_i.norm(), 0.0, 1e-12, "vector 4b L_sys_z == 0");
}

void test_pd_attitude_control_driving_rwa() {
    const Mat3 i_cm = Mat3::diagonal(120.0, 150.0, 180.0);
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {400.0, {}, i_cm};
    SpacecraftAssembly sc({hull}, {});

    const Vec3 kp{8.0, 8.0, 8.0};
    const Vec3 kd{40.0, 40.0, 40.0};
    const Quat q_des = Quat::identity();
    const Quat q_pos = Quat::from_axis_angle({0.0, 0.0, 1.0}, 2.4);
    const Quat q_neg = {-q_pos.w, -q_pos.x, -q_pos.y, -q_pos.z};

    // shortest-arc double cover check on q and -q
    Actuated6DofConfig c_pos;
    c_pos.rotational_mode = ActuatedRotationalMode::ConstantInertia;
    c_pos.initial_q_bi = q_pos;
    c_pos.initial_omega_b_rad_s = {0.02, -0.015, 0.03};
    c_pos.reaction_wheels = make_triad_rwa(50.0, 200.0);
    c_pos.initial_wheel_momenta_n_m_s = {1.5, -0.5, 0.8};
    c_pos.attitude_mode = AttitudeControlMode::PdToReactionWheels;
    c_pos.pd_controller.gains = {kp, kd, 0.0};
    c_pos.pd_controller.q_des_bi = q_des;
    c_pos.rk45.rtol = 1e-10;

    Actuated6DofConfig c_neg = c_pos;
    c_neg.initial_q_bi = q_neg;
    Actuated6DofRunner r_pos(sc, c_pos);
    Actuated6DofRunner r_neg(sc, c_neg);
    expect_vec_near(r_pos.snapshot().tau_pd_b_n_m, r_neg.snapshot().tau_pd_b_n_m, 1e-14,
                    "pd shortest-arc q and -q identical torque");

    // exact 180-deg double cover check
    Actuated6DofConfig c_180a = c_pos;
    c_180a.initial_q_bi = {0.0, 0.0, 1.0, 0.0};
    Actuated6DofConfig c_180b = c_180a;
    c_180b.initial_q_bi = {0.0, 0.0, -1.0, 0.0};
    Actuated6DofRunner r_180a(sc, c_180a);
    Actuated6DofRunner r_180b(sc, c_180b);
    expect_vec_near(r_180a.snapshot().tau_pd_b_n_m, r_180b.snapshot().tau_pd_b_n_m, 1e-14,
                    "pd 180-deg deterministic tie-break");

    // lyapunov monotonic decrease and asymptotic settling
    const auto s0 = r_pos.snapshot();
    expect_true(s0.conservation.spin_angular_momentum_i == ConservationTag::ConservedCheck,
                "pd->rwa spin L conserved tag");
    double v_prev = lyapunov_energy(kp, q_des, s0.state.q_bi, i_cm, s0.state.omega_b);
    for (int k = 1; k <= 40; ++k) {
        run_checked(r_pos, 1.5 * k, "pd->rwa step");
        const auto sk = r_pos.snapshot();
        const double v_cur = lyapunov_energy(kp, q_des, sk.state.q_bi, i_cm, sk.state.omega_b);
        expect_true(std::isfinite(v_cur) && v_cur <= v_prev + 1e-10,
                    "pd->rwa lyapunov non-increasing");
        v_prev = v_cur;
    }
    const auto sf = r_pos.snapshot();
    expect_true(std::abs(sf.state.q_bi.w) > 0.9999, "pd->rwa settled attitude");
    expect_true(sf.state.omega_b.norm() < 1e-3, "pd->rwa settled rate");
    const double dl_rel = (sf.spin_angular_momentum_i - s0.spin_angular_momentum_i).norm() /
                          s0.spin_angular_momentum_i.norm();
    expect_true(std::isfinite(dl_rel) && dl_rel <= 1e-10, "pd->rwa L_sys conserved");

    // pd external ideal sets spin l to diagnostic_only
    Actuated6DofConfig c_ext;
    c_ext.central_body = phys::earth_j2000();
    c_ext.rotational_mode = ActuatedRotationalMode::ConstantInertia;
    c_ext.initial_r_cm_i_m = {7.0e6, 0.0, 0.0};
    c_ext.initial_v_cm_i_m_s = {0.0, 7546.0, 0.0};
    c_ext.initial_q_bi = Quat::from_axis_angle({1.0, 0.0, 0.0}, 0.5);
    c_ext.attitude_mode = AttitudeControlMode::PdExternalIdeal;
    c_ext.pd_controller.gains = {kp, kd, 20.0};
    c_ext.pd_controller.omega_des_frame = DesiredRateFrame::Inertial;
    Actuated6DofRunner r_ext(sc, c_ext);
    expect_true(r_ext.snapshot().conservation.spin_angular_momentum_i ==
                    ConservationTag::DiagnosticOnly,
                "pd external ideal spin L diagnostic_only");
    expect_true(r_ext.snapshot().conservation.orbital_specific_energy ==
                    ConservationTag::ConservedCheck,
                "pd external ideal orb E conserved_check");
}

void test_coupled_variable_mass_burn_finite_area_and_idot() {
    // 1. axial_settled tank + finite-area circular nozzle analytical i_dot cross-check
    const auto sc_axial = make_bus_with_single_tank(
        Mat3::diagonal(120.0, 140.0, 60.0), 200.0,
        TankDistributionModel::AxialSettled,
        80.0, 0.5, 2.0, {0.2, -0.1, 0.4},
        {0.0, 0.0, -2.0}, {0.0, 0.0, 1.0}, 400.0, 300.0);

    const std::vector<double> m_mid{50.0};
    const std::vector<double> m_dot_mid{-2.0};
    const auto xf_t0 = sc_axial.resolved_transform_s_from_node("tank0");
    const auto ms_mid = sc_axial.evaluate(m_mid);
    const Mat3 i_dot_ana = compute_assembly_inertia_rate_cm_b(
        sc_axial, {xf_t0}, m_mid, m_dot_mid, ms_mid);
    const double dt_fd = 1e-6;
    const auto ms_p = sc_axial.evaluate({m_mid[0] + m_dot_mid[0] * dt_fd});
    const auto ms_m = sc_axial.evaluate({m_mid[0] - m_dot_mid[0] * dt_fd});
    const Mat3 i_dot_fd = (ms_p.inertia_cm_kg_m2 - ms_m.inertia_cm_kg_m2) * (0.5 / dt_fd);
    expect_mat_near(i_dot_ana, i_dot_fd, 1e-6, "axial_settled i_dot vs central fd");
    expect_mat_near(i_dot_ana, i_dot_ana.transpose(), 1e-14, "axial_settled i_dot symmetric");

    // 2. fixed_centroid_lumped analytical i_dot cross-check
    const auto sc_lump = make_bus_with_single_tank(
        Mat3::diagonal(120.0, 140.0, 60.0), 200.0,
        TankDistributionModel::FixedCentroidLumped,
        80.0, 0.5, 2.0, {0.2, -0.1, 0.4},
        {0.0, 0.0, -2.0}, {0.0, 0.0, 1.0}, 400.0, 300.0);
    const auto ms_lm = sc_lump.evaluate(m_mid);
    const Mat3 i_dot_l_ana = compute_assembly_inertia_rate_cm_b(
        sc_lump, {sc_lump.resolved_transform_s_from_node("tank0")}, m_mid, m_dot_mid, ms_lm);
    const auto ms_lp = sc_lump.evaluate({m_mid[0] + m_dot_mid[0] * dt_fd});
    const auto ms_ln = sc_lump.evaluate({m_mid[0] - m_dot_mid[0] * dt_fd});
    const Mat3 i_dot_l_fd = (ms_lp.inertia_cm_kg_m2 - ms_ln.inertia_cm_kg_m2) * (0.5 / dt_fd);
    expect_mat_near(i_dot_l_ana, i_dot_l_fd, 1e-6, "lumped i_dot vs central fd");

    // 3. finite-area vs point-exit axial spin damping + flameout
    const double thrust = 1470.9975; // ~0.5 kg/s at isp=300s
    const double mdot = mass_flow_rate_kg_s(thrust, 300.0);
    const double t_dep = 10.0 / mdot;
    auto make_spin_cfg = [&](double exit_r) {
        Actuated6DofConfig c;
        c.rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
        c.initial_omega_b_rad_s = {0.5, 0.0, 0.0};
        c.initial_tank_masses_kg = {10.0};
        c.tank_node_ids = {"tank0"};
        c.thruster_burns.push_back({0, 0.0, t_dep + 5.0, 1.0});
        c.thruster_nozzles.push_back({0, true, {-2.0, 0.0, 0.0}, true, {-1.0, 0.0, 0.0}, exit_r});
        c.rk45.rtol = 1e-10;
        return c;
    };
    const auto sc_spin = make_bus_with_single_tank(
        Mat3::diagonal(20.0, 100.0, 100.0), 200.0,
        TankDistributionModel::AxialSettled,
        20.0, 0.2, 0.5, {0.0, 0.0, 0.0},
        {-2.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, thrust, 300.0);

    Actuated6DofRunner r_area(sc_spin, make_spin_cfg(0.8));
    Actuated6DofRunner r_point(sc_spin, make_spin_cfg(0.0));

    // verify mid-burn telemetry, metadata, diagnostic tags, monotonic depletion
    run_checked(r_area, 0.4 * t_dep, "cv finite-area mid-burn 1");
    const auto sa1 = r_area.snapshot();
    expect_true(sa1.nozzle_model == "uniform_circular_finite_area", "finite-area nozzle label");
    expect_true(!sa1.uses_point_exit_approx, "finite-area not point-exit");
    expect_true(sa1.has_active_outflow, "finite-area active outflow");
    expect_true(sa1.rotational_flow_model == "quasi_steady_no_internal_swirl",
                "quasi_steady metadata");
    expect_true(sa1.conservation.spin_angular_momentum_i == ConservationTag::DiagnosticOnly &&
                sa1.conservation.rotational_kinetic_energy == ConservationTag::DiagnosticOnly &&
                sa1.conservation.orbital_specific_energy == ConservationTag::DiagnosticOnly &&
                sa1.conservation.orbital_angular_momentum == ConservationTag::DiagnosticOnly &&
                sa1.conservation.linear_momentum == ConservationTag::DiagnosticOnly &&
                sa1.conservation.total_mechanical_energy == ConservationTag::DiagnosticOnly,
                "cv burn all tags diagnostic_only");
    expect_true(sa1.com_dot_in_s_m_s.norm() > 0.0, "axial_settled com_dot nonzero");
    expect_true(sa1.i_dot_cm_b_kg_m2_s.frobenius_norm() > 0.0, "i_dot nonzero during burn");

    const Vec3 expected_vs = sa1.state.v_cm_i -
        sa1.state.q_bi.rotate(sa1.state.omega_b.cross(sa1.com_in_s_m) + sa1.com_dot_in_s_m_s);
    expect_vec_near(sa1.structural_datum.velocity_i_m_s, expected_vs, 1e-12,
                    "datum velocity matches analytical com_dot");

    run_checked(r_area, 0.8 * t_dep, "cv finite-area mid-burn 2");
    const auto sa2 = r_area.snapshot();
    expect_true(sa2.state.tank_masses_kg[0] < sa1.state.tank_masses_kg[0],
                "propellant depletes monotonically");

    run_checked(r_point, 0.8 * t_dep, "cv point-exit mid-burn");
    const auto sp2 = r_point.snapshot();
    expect_true(sp2.nozzle_model == "point_exit_approx", "point-exit nozzle label");
    expect_true(sp2.uses_point_exit_approx, "point-exit flag true");
    // finite-area adds r_n^2 / 2 axial spin damping term
    expect_true(sa2.state.omega_b.x < sp2.state.omega_b.x,
                "finite-area damps axial spin more than point-exit");

    // exact flameout termination
    run_checked(r_area, t_dep + 5.0, "cv finite-area flameout");
    const auto sa_end = r_area.snapshot();
    expect_true(sa_end.tank_depleted[0], "cv tank depleted flag");
    expect_near(sa_end.state.tank_masses_kg[0], 0.0, 0.0, "cv tank exact zero post-flameout");
    expect_near(sa_end.net_force_b_n.norm(), 0.0, 0.0, "cv zero thrust post-flameout");
    expect_true(!sa_end.has_active_outflow, "cv zero outflow post-flameout");

    // mixed nozzle label check
    ComponentNode hull_m;
    hull_m.id = "hull_m";
    hull_m.dry_mass = {200.0, {}, Mat3::diagonal(50.0, 50.0, 50.0)};
    ComponentNode tm;
    tm.id = "tm";
    tm.parent_id = "hull_m";
    tm.dry_mass = phys::point_mass(0.0, {});
    tm.tank = TankSpec{"TM", TankDistributionModel::FixedCentroidLumped, 50.0, 0.3, 0.6};
    ThrusterMount m0{"m0", "hull_m", {0.0, 0.0, -1.0}, {0.0, 0.0, 1.0}, 10.0, 300.0, 0};
    ThrusterMount m1{"m1", "hull_m", {0.0, 0.0, -1.0}, {0.0, 0.0, 1.0}, 10.0, 300.0, 0};
    SpacecraftAssembly sc_mix({hull_m, tm}, {m0, m1});
    Actuated6DofConfig c_mix;
    c_mix.rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
    c_mix.initial_tank_masses_kg = {20.0};
    c_mix.tank_node_ids = {"tm"};
    c_mix.thruster_burns.push_back({0, 0.0, 2.0, 1.0});
    c_mix.thruster_burns.push_back({1, 0.0, 2.0, 1.0});
    c_mix.thruster_nozzles.push_back({0, false, {}, false, {}, 0.4});
    c_mix.thruster_nozzles.push_back({1, false, {}, false, {}, 0.0});
    Actuated6DofRunner r_mix(sc_mix, c_mix);
    expect_true(r_mix.snapshot().nozzle_model == "mixed", "mixed nozzle label");
}

void test_coupled_orbital_perturbations() {
    // vector 4f geometry + leo drag + srp cylindrical umbra transition
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {500.0, {}, Mat3::diagonal(100.0, 250.0, 300.0)};
    SpacecraftAssembly sc({hull}, {});

    const double inv_s2 = 1.0 / std::sqrt(2.0);
    const double r_leo = 7.0e6;
    const double v_leo = std::sqrt(kEarthDe440Mu / r_leo);
    const double au = warpcad::units::kAstronomicalUnitM;

    Actuated6DofConfig cfg;
    cfg.central_body = {kEarthDe440Mu, kEarthEqRadius};
    cfg.rotational_mode = ActuatedRotationalMode::ConstantInertia;
    // start in sunlight just outside earth cylindrical umbra behind +x sun
    cfg.initial_r_cm_i_m = {r_leo * inv_s2, r_leo * inv_s2, 0.0};
    cfg.initial_v_cm_i_m_s = {-v_leo * inv_s2, v_leo * inv_s2, 0.0};
    cfg.initial_q_bi = Quat::identity();
    cfg.drag.atmosphere.enabled = true;
    cfg.drag.atmosphere.body_id = "earth";
    cfg.drag.atmosphere.eq_radius_m = kEarthEqRadius;
    cfg.drag.atmosphere.rho_ref_kg_m3 = 3.725e-12;
    cfg.drag.atmosphere.h_ref_m = 400000.0;
    cfg.drag.atmosphere.scale_height_m = 60000.0;
    cfg.drag.atmosphere.h_max_cutoff_m = 1.0e6;
    cfg.drag.atmosphere.planet_omega_i_rad_s = {0.0, 0.0, 7.2921159e-5};
    cfg.drag.cd = 2.2;
    cfg.drag.area_m2 = 4.0;
    cfg.drag.r_cp_in_s_m = {0.5, 0.0, 0.0};
    cfg.srp.enabled = true;
    cfg.srp.sun_position_i_m = {au, 0.0, 0.0};
    cfg.srp.reflectivity_cr = 1.4;
    cfg.srp.area_m2 = 10.0;
    cfg.srp.occulting_bodies = {{"earth", {0.0, 0.0, 0.0}, kEarthEqRadius}};
    cfg.gravity_gradient.enabled = true;
    cfg.gravity_gradient.body_id = "earth";
    cfg.gravity_gradient.mu_m3_s2 = kEarthDe440Mu;
    cfg.gravity_gradient.min_radius_m = kEarthEqRadius;
    cfg.rk45.rtol = 1e-10;

    Actuated6DofRunner runner(sc, cfg);
    const auto s0 = runner.snapshot();
    expect_true(s0.shadow_model == "cylindrical_umbra", "srp shadow_model metadata");
    expect_true(s0.drag_active, "drag active at leo altitude");
    expect_true(!s0.srp_in_shadow, "starts in sunlight");
    expect_true(s0.tau_drag_b_n_m.norm() > 0.0, "off-com drag creates torque");
    expect_vec_near(s0.tau_gg_b_n_m, {0.0, 0.0, 2.614725888894315e-4}, 1e-12,
                    "vector 4f gravity gradient torque at t=0");
    expect_true(s0.conservation.spin_angular_momentum_i == ConservationTag::DiagnosticOnly &&
                s0.conservation.orbital_specific_energy == ConservationTag::DiagnosticOnly &&
                s0.conservation.orbital_angular_momentum == ConservationTag::DiagnosticOnly &&
                s0.conservation.linear_momentum == ConservationTag::DiagnosticOnly &&
                s0.conservation.rotational_kinetic_energy == ConservationTag::DiagnosticOnly &&
                s0.conservation.total_mechanical_energy == ConservationTag::DiagnosticOnly,
                "perturbations all tags diagnostic_only");

    // propagate across terminator into earth cylindrical umbra (-x hemisphere)
    run_checked(runner, 2200.0, "orbital perturbation umbra transition");
    const auto s_umb = runner.snapshot();
    expect_true(s_umb.srp_in_shadow, "entered cylindrical umbra");
    expect_true(s_umb.occulted_by_id == "earth", "occulted by earth");
    expect_true(s_umb.state.r_cm_i.x < 0.0, "spacecraft behind earth");
    expect_true(s_umb.state.omega_b.norm() > 0.0, "gg and drag induced rotation");

    // verify strict vacuum cutoff above h_max_cutoff_m
    Actuated6DofConfig cfg_hi = cfg;
    cfg_hi.initial_r_cm_i_m = {kEarthEqRadius + 2.0e6, 0.0, 0.0};
    cfg_hi.initial_v_cm_i_m_s = {0.0, std::sqrt(kEarthDe440Mu / cfg_hi.initial_r_cm_i_m.x), 0.0};
    Actuated6DofRunner r_hi(sc, cfg_hi);
    expect_true(!r_hi.snapshot().drag_active, "drag inactive above cutoff");
    expect_near(r_hi.snapshot().tau_drag_b_n_m.norm(), 0.0, 0.0, "zero drag torque above cutoff");
}

void test_rcs_allocation_coupled_variable_mass() {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {150.0, {}, Mat3::diagonal(50.0, 50.0, 50.0)};
    ComponentNode tank;
    tank.id = "rcs_tank";
    tank.parent_id = "hull";
    tank.dry_mass = phys::point_mass(0.0, {});
    tank.tank = TankSpec{"RCS", TankDistributionModel::FixedCentroidLumped, 10.0, 0.25, 0.5};
    SpacecraftAssembly sc({hull, tank}, {});

    // 1. orthogonal exact closed-loop pd->rcs
    Actuated6DofConfig cfg;
    cfg.rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
    cfg.initial_q_bi = Quat::from_axis_angle({0.0, 0.0, 1.0}, 0.4);
    cfg.initial_tank_masses_kg = {10.0};
    cfg.tank_node_ids = {"rcs_tank"};
    cfg.rcs_thrusters = make_orthogonal_rcs(5.0, 220.0, 1.0, 0);
    cfg.attitude_mode = AttitudeControlMode::PdToRcs;
    cfg.pd_controller.gains = {{4.0, 4.0, 4.0}, {14.0, 14.0, 14.0}, 2.0};
    cfg.pd_controller.q_des_bi = Quat::identity();
    cfg.rk45.rtol = 1e-10;

    Actuated6DofRunner r_exact(sc, cfg);
    const auto s0 = r_exact.snapshot();
    expect_true(!s0.rcs_saturated, "orthogonal rcs unsaturated");
    expect_near(s0.rcs_residual_torque_b_n_m.norm(), 0.0, 1e-12, "orthogonal rcs exact residual");
    run_checked(r_exact, 25.0, "pd->rcs settling");
    const auto s1 = r_exact.snapshot();
    expect_true(s1.state.tank_masses_kg[0] < 10.0 && s1.state.tank_masses_kg[0] > 0.0,
                "rcs consumed propellant");
    expect_true(std::abs(s1.state.q_bi.w) > 0.999, "pd->rcs converged toward target");

    // 2. saturated open-loop rcs torque demand
    Actuated6DofConfig cfg_sat = cfg;
    cfg_sat.attitude_mode = AttitudeControlMode::None;
    cfg_sat.open_loop_rcs_torque_b_n_m = {0.0, 0.0, 20.0};
    Actuated6DofRunner r_sat(sc, cfg_sat);
    const auto ss = r_sat.snapshot();
    expect_true(ss.rcs_saturated, "over-demanded rcs saturated");
    expect_true(ss.rcs_residual_torque_b_n_m.norm() > 10.0, "saturated rcs reports residual");

    // 3. rcs tank depletion flameout
    Actuated6DofConfig cfg_dep = cfg_sat;
    cfg_dep.initial_tank_masses_kg = {0.005};
    cfg_dep.open_loop_rcs_torque_b_n_m = {0.0, 0.0, 5.0};
    Actuated6DofRunner r_dep(sc, cfg_dep);
    run_checked(r_dep, 10.0, "rcs depletion flameout");
    const auto sd = r_dep.snapshot();
    expect_true(sd.tank_depleted[0], "rcs tank depleted flag");
    expect_near(sd.state.tank_masses_kg[0], 0.0, 0.0, "rcs tank exact zero");
    expect_near(sd.tau_rcs_b_n_m.norm(), 0.0, 0.0, "rcs zero torque post-flameout");
    expect_near(sd.net_force_b_n.norm(), 0.0, 0.0, "rcs zero force post-flameout");
}

void test_rk45_rtol_convergence() {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {500.0, {}, Mat3::diagonal(100.0, 200.0, 300.0)};
    SpacecraftAssembly sc({hull}, {});

    const double r0 = 7.0e6;
    const double v0 = std::sqrt(phys::earth_j2000().mu_m3_s2 / r0);
    const std::array<double, 3> rtols{1e-6, 1e-8, 1e-10};
    std::array<double, 3> l_errs{};
    std::array<std::size_t, 3> steps{};

    for (std::size_t i = 0; i < rtols.size(); ++i) {
        Actuated6DofConfig cfg;
        cfg.central_body = phys::earth_j2000();
        cfg.rotational_mode = ActuatedRotationalMode::ConstantInertia;
        cfg.initial_r_cm_i_m = {r0, 0.0, 0.0};
        cfg.initial_v_cm_i_m_s = {0.0, v0, 0.0};
        cfg.initial_q_bi = Quat::identity();
        cfg.initial_omega_b_rad_s = {0.3, 0.2, 0.5};
        cfg.reaction_wheels = make_triad_rwa(1.0, 50.0);
        cfg.initial_wheel_momenta_n_m_s = {1.0, -2.0, 3.0};
        cfg.rk45.rtol = rtols[i];
        cfg.rk45.atol_pos_m = std::min(1e-6, rtols[i] * 10.0);
        cfg.rk45.atol_vel_m_s = std::min(1e-9, rtols[i] * 0.1);
        cfg.rk45.atol_quat = std::min(1e-12, rtols[i] * 0.1);
        cfg.rk45.atol_omega_rad_s = std::min(1e-12, rtols[i] * 0.1);
        cfg.rk45.atol_wheel_n_m_s = std::min(1e-12, rtols[i] * 0.1);
        cfg.rk45.h_max_s = 10.0;

        Actuated6DofRunner runner(sc, cfg);
        const auto s0 = runner.snapshot();
        run_checked(runner, 40.0, "rk45 convergence run");
        const auto s1 = runner.snapshot();
        l_errs[i] = (s1.spin_angular_momentum_i - s0.spin_angular_momentum_i).norm() /
                    s0.spin_angular_momentum_i.norm();
        steps[i] = s1.accepted_steps;
        std::cout << "P4D-RK45 rtol=" << rtols[i]
                  << " dL_sys_rel=" << l_errs[i]
                  << " accepted=" << s1.accepted_steps
                  << " rejected=" << s1.rejected_steps << '\n';
    }

    expect_true(l_errs[1] < l_errs[0] && l_errs[2] < l_errs[1],
                "p4d rk45 dL_sys_rel decreases monotonically");
    expect_true(steps[1] > steps[0] && steps[2] > steps[1],
                "p4d rk45 accepted steps grow monotonically");
}

void test_failure_and_edge_handling() {
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {400.0, {}, Mat3::diagonal(100.0, 150.0, 200.0)};
    SpacecraftAssembly sc({hull}, {});

    // 1. surface impact (mid-trajectory plunge)
    {
        Actuated6DofConfig cfg;
        cfg.central_body = phys::earth_j2000();
        cfg.rotational_mode = ActuatedRotationalMode::ConstantInertia;
        cfg.initial_r_cm_i_m = {kEarthEqRadius + 10000.0, 0.0, 0.0};
        cfg.initial_v_cm_i_m_s = {-500.0, 0.0, 0.0};
        cfg.rk45.h_initial_s = 1.0;
        Actuated6DofRunner runner(sc, cfg);
        const SimStatus st = runner.run_until(100.0);
        const auto snap = runner.snapshot();
        expect_true(st == SimStatus::ImpactOrSingularity, "mid-traj impact status");
        expect_true(snap.impact_body_id == "central_body", "impact body id");
        expect_near(snap.time_s, snap.last_accepted_time_s, 0.0, "impact synced time");
        expect_true(snap.state.r_cm_i.norm() > kEarthEqRadius, "impact preserved last accepted pos");
        // terminal failure stays sticky on repeated run_until
        expect_true(runner.run_until(200.0) == SimStatus::ImpactOrSingularity,
                    "terminal impact sticky");
    }

    // 2. max_steps_exceeded failure snapshot consistency + independent telemetry recompute
    {
        Actuated6DofConfig cfg;
        cfg.central_body = phys::earth_j2000();
        cfg.rotational_mode = ActuatedRotationalMode::ConstantInertia;
        cfg.initial_r_cm_i_m = {7.0e6, 0.0, 0.0};
        cfg.initial_v_cm_i_m_s = {0.0, std::sqrt(cfg.central_body.mu_m3_s2 / 7.0e6), 0.0};
        cfg.initial_omega_b_rad_s = {0.2, -0.1, 0.3};
        cfg.reaction_wheels = make_triad_rwa(1.0, 50.0);
        cfg.initial_wheel_momenta_n_m_s = {1.0, 2.0, -3.0};
        cfg.gravity_gradient.enabled = true;
        cfg.gravity_gradient.mu_m3_s2 = cfg.central_body.mu_m3_s2;
        cfg.gravity_gradient.min_radius_m = cfg.central_body.min_radius_m;
        cfg.rk45.h_initial_s = 0.5;
        cfg.rk45.h_max_s = 2.0;
        cfg.rk45.max_total_steps = 3;

        Actuated6DofRunner runner(sc, cfg);
        const SimStatus st = runner.run_until(500.0);
        const auto snap = runner.snapshot();
        expect_true(st == SimStatus::MaxStepsExceeded, "max_steps status");
        expect_true(snap.status == SimStatus::MaxStepsExceeded, "max_steps snap status");
        expect_true(snap.time_s > 0.0 && snap.time_s < 500.0, "max_steps partial time");
        expect_near(snap.time_s, snap.last_accepted_time_s, 0.0, "max_steps synced time");
        expect_true(snap.accepted_steps == 3, "max_steps accepted count");
        expect_true(snap.derived_telemetry_valid, "max_steps derived_telemetry_valid");

        const Quat q_u = snap.state.q_bi.normalized();
        const Vec3 l_exp = q_u.rotate(
            Mat3::diagonal(100.0, 150.0, 200.0) * snap.state.omega_b +
            Vec3{snap.state.wheel_momenta_n_m_s[0],
                 snap.state.wheel_momenta_n_m_s[1],
                 snap.state.wheel_momenta_n_m_s[2]});
        expect_vec_near(snap.spin_angular_momentum_i, l_exp, 1e-12,
                        "max_steps recomputed spin L matches");
        const double e_orb_exp = 0.5 * snap.state.v_cm_i.norm_sq() -
                                 cfg.central_body.mu_m3_s2 / snap.state.r_cm_i.norm();
        expect_rel_near(snap.orbital_specific_energy_j_kg, e_orb_exp, 1e-12,
                        "max_steps recomputed orbital E matches");
    }

    // 3. wheel momentum saturation clamping (upper and lower bounds)
    {
        Actuated6DofConfig cfg_hi;
        cfg_hi.rotational_mode = ActuatedRotationalMode::ConstantInertia;
        cfg_hi.reaction_wheels = {ReactionWheelSpec::symmetric("rw_z", {0.0, 0.0, 1.0}, 1.0, 5.0)};
        cfg_hi.initial_wheel_momenta_n_m_s = {4.0};
        // tau_rw = -0.5 -> h_dot = +0.5 pushes wheel into upper bound 5.0 at t=2s
        cfg_hi.open_loop_wheel_torques_n_m = {-0.5};
        cfg_hi.rk45.rtol = 1e-10;
        Actuated6DofRunner r_hi(sc, cfg_hi);
        const auto s0 = r_hi.snapshot();
        run_checked(r_hi, 6.0, "wheel upper saturation run");
        const auto sf = r_hi.snapshot();
        expect_near(sf.state.wheel_momenta_n_m_s[0], 5.0, 0.0, "wheel clamped at h_max");
        expect_true(sf.rwa_momentum_saturated, "wheel upper saturation flag");
        expect_near(sf.tau_rw_b_n_m.norm(), 0.0, 0.0, "zero tau_rw at upper saturation");
        expect_vec_near(sf.spin_angular_momentum_i, s0.spin_angular_momentum_i, 1e-10,
                        "L_sys preserved through upper saturation");

        Actuated6DofConfig cfg_lo = cfg_hi;
        cfg_lo.initial_wheel_momenta_n_m_s = {-4.0};
        cfg_lo.open_loop_wheel_torques_n_m = {0.5}; // h_dot = -0.5 -> lower bound -5.0
        Actuated6DofRunner r_lo(sc, cfg_lo);
        const auto sl0 = r_lo.snapshot();
        run_checked(r_lo, 6.0, "wheel lower saturation run");
        const auto slf = r_lo.snapshot();
        expect_near(slf.state.wheel_momenta_n_m_s[0], -5.0, 0.0, "wheel clamped at h_min");
        expect_true(slf.rwa_momentum_saturated, "wheel lower saturation flag");
        expect_near(slf.tau_rw_b_n_m.norm(), 0.0, 0.0, "zero tau_rw at lower saturation");
        expect_vec_near(slf.spin_angular_momentum_i, sl0.spin_angular_momentum_i, 1e-10,
                        "L_sys preserved through lower saturation");
    }

    // 4. invalid config, bad inertia, non-unit quat, step/target errors
    {
        auto throws_domain = [](auto fn) {
            try {
                fn();
            } catch (const std::domain_error&) {
                return true;
            }
            return false;
        };
        auto throws_invalid = [](auto fn) {
            try {
                fn();
            } catch (const std::invalid_argument&) {
                return true;
            }
            return false;
        };

        // bad triangle-inequality inertia rejected at assembly/runner boundary
        ComponentNode bad_hull;
        bad_hull.id = "bad";
        bad_hull.dry_mass = {100.0, {}, Mat3::diagonal(10.0, 10.0, 50.0)};
        expect_true(throws_domain([&] {
            SpacecraftAssembly sc_bad({bad_hull}, {});
            Actuated6DofRunner r(sc_bad, {});
            (void)r;
        }), "reject invalid inertia tensor");

        // runner rejects invalid actuator and nozzle configs
        Actuated6DofConfig c_norw;
        c_norw.attitude_mode = AttitudeControlMode::PdToReactionWheels;
        expect_true(throws_domain([&] { Actuated6DofRunner r(sc, c_norw); (void)r; }),
                    "reject pd->rwa without wheels");

        Actuated6DofConfig c_norcs;
        c_norcs.attitude_mode = AttitudeControlMode::PdToRcs;
        expect_true(throws_domain([&] { Actuated6DofRunner r(sc, c_norcs); (void)r; }),
                    "reject pd->rcs without rcs thrusters");

        Actuated6DofConfig c_negpd;
        c_negpd.attitude_mode = AttitudeControlMode::PdExternalIdeal;
        c_negpd.pd_controller.gains = {{-1.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.0};
        expect_true(throws_domain([&] { Actuated6DofRunner r(sc, c_negpd); (void)r; }),
                    "reject negative pd gain");

        Actuated6DofConfig c_ow_sz;
        c_ow_sz.reaction_wheels = {ReactionWheelSpec::symmetric("rw_z", {0.0, 0.0, 1.0}, 1.0, 5.0)};
        c_ow_sz.initial_wheel_momenta_n_m_s = {0.0};
        c_ow_sz.open_loop_wheel_torques_n_m = {0.1, 0.2};
        expect_true(throws_invalid([&] { Actuated6DofRunner r(sc, c_ow_sz); (void)r; }),
                    "reject open-loop wheel torque size mismatch");

        // non-unit initial quaternion
        Actuated6DofConfig c_q;
        c_q.initial_q_bi = {2.0, 0.0, 0.0, 0.0};
        expect_true(throws_domain([&] { Actuated6DofRunner r(sc, c_q); (void)r; }),
                    "reject non-unit initial quaternion");

        // missing tank_node_ids with active cv burn
        const auto sc_t = make_bus_with_single_tank(
            Mat3::diagonal(50.0, 50.0, 50.0), 100.0,
            TankDistributionModel::FixedCentroidLumped,
            20.0, 0.3, 0.6, {}, {0.0, 0.0, -1.0}, {0.0, 0.0, 1.0}, 10.0, 300.0);
        Actuated6DofConfig c_notid;
        c_notid.rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
        c_notid.initial_tank_masses_kg = {10.0};
        c_notid.thruster_burns.push_back({0, 0.0, 1.0, 1.0});
        expect_true(throws_domain([&] { Actuated6DofRunner r(sc_t, c_notid); (void)r; }),
                    "reject missing tank_node_ids");

        // mismatched initial_tank_masses_kg size
        Actuated6DofConfig c_tsize;
        c_tsize.initial_tank_masses_kg = {1.0, 2.0};
        expect_true(throws_invalid([&] { Actuated6DofRunner r(sc_t, c_tsize); (void)r; }),
                    "reject tank mass size mismatch");

        // invalid negative exit radius
        Actuated6DofConfig c_noz;
        c_noz.initial_tank_masses_kg = {10.0};
        c_noz.thruster_nozzles.push_back({0, false, {}, false, {}, -0.1});
        expect_true(throws_domain([&] { Actuated6DofRunner r(sc_t, c_noz); (void)r; }),
                    "reject negative nozzle exit radius");

        // non-positive step and backwards run_until
        Actuated6DofRunner r_ok(sc, {});
        expect_true(r_ok.step(0.0) == SimStatus::InvalidConfig, "reject zero step");
        Actuated6DofRunner r_ok2(sc, {});
        expect_true(r_ok2.run_until(-1.0) == SimStatus::InvalidConfig, "reject negative target_t");

        // empty-tank startup flameout completes cleanly with zero thrust
        Actuated6DofConfig c_empty;
        c_empty.rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
        c_empty.initial_tank_masses_kg = {0.0};
        c_empty.tank_node_ids = {"tank0"};
        c_empty.thruster_burns.push_back({0, 0.0, 5.0, 1.0});
        Actuated6DofRunner r_empty(sc_t, c_empty);
        expect_true(r_empty.snapshot().tank_depleted[0], "empty tank flagged depleted at init");
        run_checked(r_empty, 5.0, "empty tank clean run");
        expect_near(r_empty.snapshot().net_force_b_n.norm(), 0.0, 0.0, "empty tank zero thrust");
    }

    // 5. gravity-gradient-only tags all conservation quantities diagnostic_only
    {
        Actuated6DofConfig c_gg;
        c_gg.central_body = {kEarthDe440Mu, kEarthEqRadius};
        c_gg.rotational_mode = ActuatedRotationalMode::ConstantInertia;
        c_gg.initial_r_cm_i_m = {7.0e6, 0.0, 0.0};
        c_gg.initial_v_cm_i_m_s = {0.0, std::sqrt(kEarthDe440Mu / 7.0e6), 0.0};
        c_gg.gravity_gradient.enabled = true;
        c_gg.gravity_gradient.body_id = "earth";
        c_gg.gravity_gradient.mu_m3_s2 = kEarthDe440Mu;
        c_gg.gravity_gradient.min_radius_m = kEarthEqRadius;
        Actuated6DofRunner r_gg(sc, c_gg);
        const auto s_gg = r_gg.snapshot();
        expect_true(s_gg.conservation.linear_momentum == ConservationTag::DiagnosticOnly &&
                    s_gg.conservation.spin_angular_momentum_i == ConservationTag::DiagnosticOnly &&
                    s_gg.conservation.rotational_kinetic_energy == ConservationTag::DiagnosticOnly &&
                    s_gg.conservation.orbital_specific_energy == ConservationTag::DiagnosticOnly &&
                    s_gg.conservation.orbital_angular_momentum == ConservationTag::DiagnosticOnly &&
                    s_gg.conservation.total_mechanical_energy == ConservationTag::DiagnosticOnly,
                    "gg-only all tags diagnostic_only");
    }

    // 6. sub-ulp tank depletion and wheel saturation snap cleanly at t_s
    {
        const double thrust_1kg_s = 300.0 * warpcad::units::kStandardGravity;
        const auto sc_tiny = make_bus_with_single_tank(
            Mat3::diagonal(50.0, 50.0, 50.0), 100.0,
            TankDistributionModel::FixedCentroidLumped,
            20.0, 0.3, 0.6, {}, {0.0, 0.0, -1.0}, {0.0, 0.0, 1.0}, thrust_1kg_s, 300.0);
        Actuated6DofConfig c_ulp_dep;
        c_ulp_dep.rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
        c_ulp_dep.initial_tank_masses_kg = {1e-17};
        c_ulp_dep.tank_node_ids = {"tank0"};
        c_ulp_dep.thruster_burns.push_back({0, 10.0, 20.0, 1.0});
        Actuated6DofRunner r_ulp_dep(sc_tiny, c_ulp_dep);
        run_checked(r_ulp_dep, 10.0, "sub-ulp tank coast to burn start");
        run_checked(r_ulp_dep, 15.0, "sub-ulp tank depletion snap");
        const auto sd = r_ulp_dep.snapshot();
        expect_true(sd.tank_depleted[0], "sub-ulp tank depleted flag");
        expect_near(sd.state.tank_masses_kg[0], 0.0, 0.0, "sub-ulp tank exact zero");
        expect_near(sd.net_force_b_n.norm(), 0.0, 0.0, "sub-ulp tank zero thrust");

        // true sub-ulp wheel saturation: nextafter(1.0, 0.0) is strictly < 1.0 by 1.11e-16
        // coast at t in [0, 10) with zero torque, then burn [10, 12] so t_sat rounds to t_s
        ComponentNode hull_u;
        hull_u.id = "hull_u";
        hull_u.dry_mass = {100.0, {}, Mat3::diagonal(50.0, 50.0, 50.0)};
        ThrusterMount e_pos{"ep", "hull_u", {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 100.0, 300.0};
        ThrusterMount e_neg{"en", "hull_u", {1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, 100.0, 300.0};
        SpacecraftAssembly sc_ulp_rw({hull_u}, {e_pos, e_neg});

        Actuated6DofConfig c_ulp_hi;
        c_ulp_hi.rotational_mode = ActuatedRotationalMode::ConstantInertia;
        c_ulp_hi.reaction_wheels = {ReactionWheelSpec::symmetric("rw_z", {0.0, 0.0, 1.0}, 2.0, 1.0)};
        c_ulp_hi.initial_wheel_momenta_n_m_s = {std::nextafter(1.0, 0.0)};
        c_ulp_hi.attitude_mode = AttitudeControlMode::PdToReactionWheels;
        c_ulp_hi.pd_controller.gains = {{20.0, 20.0, 20.0}, {50.0, 50.0, 50.0}, 2.0};
        c_ulp_hi.pd_controller.q_des_bi = Quat::identity();
        c_ulp_hi.thruster_burns.push_back({0, 10.0, 12.0, 1.0});
        Actuated6DofRunner r_ulp_hi(sc_ulp_rw, c_ulp_hi);
        run_checked(r_ulp_hi, 10.0, "sub-ulp wheel upper coast to t=10");
        expect_true(r_ulp_hi.snapshot().state.wheel_momenta_n_m_s[0] < 1.0,
                    "sub-ulp wheel upper strictly below bound before burn");
        run_checked(r_ulp_hi, 12.0, "sub-ulp wheel upper clamp at t>=10");
        const auto sh = r_ulp_hi.snapshot();
        expect_near(sh.state.wheel_momenta_n_m_s[0], 1.0, 0.0, "sub-ulp wheel clamped h_max");
        expect_true(sh.rwa_momentum_saturated, "sub-ulp wheel upper sat flag");
        expect_near(sh.tau_rw_b_n_m.norm(), 0.0, 0.0, "sub-ulp wheel upper zero tau");

        Actuated6DofConfig c_ulp_lo = c_ulp_hi;
        c_ulp_lo.initial_wheel_momenta_n_m_s = {std::nextafter(-1.0, 0.0)};
        c_ulp_lo.thruster_burns = {{1, 10.0, 12.0, 1.0}};
        Actuated6DofRunner r_ulp_lo(sc_ulp_rw, c_ulp_lo);
        run_checked(r_ulp_lo, 10.0, "sub-ulp wheel lower coast to t=10");
        expect_true(r_ulp_lo.snapshot().state.wheel_momenta_n_m_s[0] > -1.0,
                    "sub-ulp wheel lower strictly above bound before burn");
        run_checked(r_ulp_lo, 12.0, "sub-ulp wheel lower clamp at t>=10");
        const auto sl = r_ulp_lo.snapshot();
        expect_near(sl.state.wheel_momenta_n_m_s[0], -1.0, 0.0, "sub-ulp wheel clamped h_min");
        expect_true(sl.rwa_momentum_saturated, "sub-ulp wheel lower sat flag");
        expect_near(sl.tau_rw_b_n_m.norm(), 0.0, 0.0, "sub-ulp wheel lower zero tau");
    }
}

void test_general_rwa_allocation_and_residual() {
    // 1. four-wheel tetrahedral pyramid satisfies sum(a_i * a_i^t) = (4/3) * i
    const double s = 1.0 / std::sqrt(3.0);
    const std::vector<ReactionWheelSpec> pyramid{
        ReactionWheelSpec::symmetric("pw0", {s, s, s}, 1.0, 10.0),
        ReactionWheelSpec::symmetric("pw1", {s, -s, -s}, 1.0, 10.0),
        ReactionWheelSpec::symmetric("pw2", {-s, s, -s}, 1.0, 10.0),
        ReactionWheelSpec::symmetric("pw3", {-s, -s, s}, 1.0, 10.0),
    };
    const std::vector<double> h_zero(4, 0.0);
    const Vec3 cmd_pyr{0.4, -0.3, 0.2};
    const auto alloc_pyr = warpcad::physics::allocate_reaction_wheel_torque(pyramid, h_zero, cmd_pyr);
    expect_true(alloc_pyr.ok && !alloc_pyr.any_torque_saturated &&
                    !alloc_pyr.any_momentum_saturated && !alloc_pyr.allocation_saturated,
                "pyramid unsaturated allocation ok");
    expect_vec_near(alloc_pyr.tau_rw_on_sc_b_n_m, cmd_pyr, 1e-13,
                    "pyramid achieved torque equals cmd not 4/3 cmd");
    expect_vec_near(alloc_pyr.residual_torque_b_n_m, {}, 1e-13,
                    "pyramid residual torque zero");
    // minimum-norm inverse satisfies t_i = (3/4) * dot(a_i, cmd)
    for (std::size_t i = 0; i < 4; ++i) {
        const double expected = 0.75 * pyramid[i].spin_axis_b.dot(cmd_pyr);
        expect_near(alloc_pyr.wheel_torque_cmds_n_m[i], expected, 1e-13,
                    "pyramid min-norm wheel share");
    }

    // coupled runner with 4-wheel pyramid delivers exact pd torque with zero residual
    const Mat3 i_cm = Mat3::diagonal(120.0, 150.0, 180.0);
    ComponentNode hull;
    hull.id = "hull";
    hull.dry_mass = {400.0, {}, i_cm};
    SpacecraftAssembly sc({hull}, {});

    Actuated6DofConfig c_pyr;
    c_pyr.rotational_mode = ActuatedRotationalMode::ConstantInertia;
    c_pyr.initial_q_bi = Quat::from_axis_angle({1.0, -0.5, 0.8}, 0.7);
    c_pyr.initial_omega_b_rad_s = {0.01, -0.02, 0.015};
    c_pyr.reaction_wheels = pyramid;
    c_pyr.initial_wheel_momenta_n_m_s = h_zero;
    c_pyr.attitude_mode = AttitudeControlMode::PdToReactionWheels;
    c_pyr.pd_controller.gains = {{2.0, 2.0, 2.0}, {10.0, 10.0, 10.0}, 0.0};
    c_pyr.pd_controller.q_des_bi = Quat::identity();
    c_pyr.rk45.rtol = 1e-10;
    Actuated6DofRunner r_pyr(sc, c_pyr);
    const auto sp0 = r_pyr.snapshot();
    expect_vec_near(sp0.tau_rw_b_n_m, sp0.tau_pd_b_n_m, 1e-13,
                    "runner pyramid tau_rw matches tau_pd");
    expect_vec_near(sp0.rwa_residual_torque_b_n_m, {}, 1e-13,
                    "runner pyramid zero rwa residual");
    expect_true(!sp0.rwa_allocation_saturated, "runner pyramid not allocation saturated");
    run_checked(r_pyr, 60.0, "runner pyramid settle");
    const auto spf = r_pyr.snapshot();
    const double dl_pyr = (spf.spin_angular_momentum_i - sp0.spin_angular_momentum_i).norm() /
                          sp0.spin_angular_momentum_i.norm();
    expect_true(std::isfinite(dl_pyr) && dl_pyr <= 1e-10, "runner pyramid L_sys conserved");
    expect_true(std::abs(spf.state.q_bi.w) > 0.99, "runner pyramid attitude converges");

    // 2. parallel wheel pair delivers exact requested x torque and exposes off-axis residual
    const std::vector<ReactionWheelSpec> parallel{
        ReactionWheelSpec::symmetric("par0", {1.0, 0.0, 0.0}, 1.5, 10.0),
        ReactionWheelSpec::symmetric("par1", {1.0, 0.0, 0.0}, 1.5, 10.0),
    };
    const auto alloc_par = warpcad::physics::allocate_reaction_wheel_torque(
        parallel, {0.0, 0.0}, {2.0, 0.5, 0.0});
    expect_true(alloc_par.ok && !alloc_par.any_torque_saturated &&
                    !alloc_par.any_momentum_saturated && alloc_par.allocation_saturated,
                "parallel pair feasible x with off-axis residual");
    expect_near(alloc_par.wheel_torque_cmds_n_m[0], 1.0, 1e-13, "parallel share 0");
    expect_near(alloc_par.wheel_torque_cmds_n_m[1], 1.0, 1e-13, "parallel share 1");
    expect_vec_near(alloc_par.tau_rw_on_sc_b_n_m, {2.0, 0.0, 0.0}, 1e-13,
                    "parallel achieved torque not doubled");
    expect_vec_near(alloc_par.residual_torque_b_n_m, {0.0, 0.5, 0.0}, 1e-13,
                    "parallel off-axis residual exact");

    // parallel pair with wheel 0 at h_min redistributes positive demand to wheel 1
    const auto alloc_par_sat = warpcad::physics::allocate_reaction_wheel_torque(
        parallel, {-10.0, 0.0}, {2.5, 0.0, 0.0});
    expect_true(alloc_par_sat.ok && alloc_par_sat.any_momentum_saturated &&
                    alloc_par_sat.any_torque_saturated && alloc_par_sat.allocation_saturated,
                "parallel momentum+torque saturation flags");
    expect_near(alloc_par_sat.wheel_torque_cmds_n_m[0], 0.0, 0.0,
                "parallel lower-bound wheel locked zero");
    expect_near(alloc_par_sat.wheel_torque_cmds_n_m[1], 1.5, 1e-13,
                "parallel free wheel hits max torque");
    expect_vec_near(alloc_par_sat.tau_rw_on_sc_b_n_m, {1.5, 0.0, 0.0}, 1e-13,
                    "parallel saturated achieved torque");
    expect_vec_near(alloc_par_sat.residual_torque_b_n_m, {1.0, 0.0, 0.0}, 1e-13,
                    "parallel saturated residual torque");

    // 3. pyramid single-wheel motor saturation redistributes to remaining 3 wheels with zero residual
    const Vec3 cmd_redist = pyramid[0].spin_axis_b * 1.4;
    const auto alloc_redist =
        warpcad::physics::allocate_reaction_wheel_torque(pyramid, h_zero, cmd_redist);
    expect_true(alloc_redist.ok && alloc_redist.any_torque_saturated &&
                    !alloc_redist.any_momentum_saturated && !alloc_redist.allocation_saturated,
                "pyramid motor sat redistributes with zero residual");
    expect_near(alloc_redist.wheel_torque_cmds_n_m[0], 1.0, 1e-13,
                "pyramid saturated wheel clamped at max");
    expect_vec_near(alloc_redist.tau_rw_on_sc_b_n_m, cmd_redist, 1e-12,
                    "pyramid redistributed torque matches cmd");
    expect_vec_near(alloc_redist.residual_torque_b_n_m, {}, 1e-12,
                    "pyramid redistributed residual zero");

    // 4. pyramid over-capacity demand exposes nonzero residual
    const Vec3 cmd_over{5.0, 0.0, 0.0};
    const auto alloc_over =
        warpcad::physics::allocate_reaction_wheel_torque(pyramid, h_zero, cmd_over);
    expect_true(alloc_over.ok && alloc_over.any_torque_saturated && alloc_over.allocation_saturated,
                "pyramid over-capacity flags saturated");
    expect_true(alloc_over.residual_torque_b_n_m.norm() > 1.0,
                "pyramid over-capacity nonzero residual");
    expect_vec_near(alloc_over.residual_torque_b_n_m,
                    cmd_over - alloc_over.tau_rw_on_sc_b_n_m, 1e-12,
                    "pyramid over-capacity residual identity");

    // 5. pyramid wheel 0 at h_max redistributes negative torque without losing cmd
    const std::vector<double> h_pw0_hi{10.0, 0.0, 0.0, 0.0};
    const Vec3 cmd_mom = pyramid[0].spin_axis_b * (-0.5);
    const auto alloc_mom =
        warpcad::physics::allocate_reaction_wheel_torque(pyramid, h_pw0_hi, cmd_mom);
    expect_true(alloc_mom.ok && alloc_mom.any_momentum_saturated &&
                    !alloc_mom.allocation_saturated,
                "pyramid mom sat redistributes with zero residual");
    expect_near(alloc_mom.wheel_torque_cmds_n_m[0], 0.0, 0.0,
                "pyramid h_max wheel locked zero");
    expect_vec_near(alloc_mom.tau_rw_on_sc_b_n_m, cmd_mom, 1e-12,
                    "pyramid mom redistributed torque matches cmd");

    // 6. reviewer 3-wheel counterexample where greedy permanent locking left residual 0.007107
    const double s2 = 1.0 / std::sqrt(2.0);
    const std::vector<ReactionWheelSpec> cex_wheels{
        ReactionWheelSpec::symmetric("cw0", {1.0, 0.0, 0.0}, 2.0, 100.0),
        ReactionWheelSpec::symmetric("cw1", {0.0, 1.0, 0.0}, 0.2, 100.0),
        ReactionWheelSpec::symmetric("cw2", {s2, s2, 0.0}, 1.0, 100.0),
    };
    const Vec3 cmd_cex{-2.5, -0.5, 0.0};
    const auto alloc_cex =
        warpcad::physics::allocate_reaction_wheel_torque(cex_wheels, {0.0, 0.0, 0.0}, cmd_cex);
    expect_true(alloc_cex.ok && alloc_cex.any_torque_saturated && !alloc_cex.allocation_saturated,
                "3-wheel counterexample exact feasible zero residual");
    expect_vec_near(alloc_cex.tau_rw_on_sc_b_n_m, cmd_cex, 1e-12,
                    "3-wheel counterexample achieved torque equals cmd");
    expect_vec_near(alloc_cex.residual_torque_b_n_m, {}, 1e-12,
                    "3-wheel counterexample zero residual");
    for (std::size_t i = 0; i < cex_wheels.size(); ++i) {
        expect_true(std::abs(alloc_cex.wheel_torque_cmds_n_m[i]) <=
                        cex_wheels[i].max_torque_n_m + 1e-15,
                    "3-wheel counterexample within motor limits");
    }

    // 7. 4-wheel skewed case requiring bound release to satisfy global kkt optimality
    auto check_kkt = [](const std::vector<ReactionWheelSpec>& specs,
                        const std::vector<double>& hw,
                        const Vec3& cmd,
                        const warpcad::physics::ReactionWheelAllocationResult& res,
                        const char* label) {
        const double scale = std::max(1.0, cmd.norm());
        const Vec3 grad_r = res.tau_rw_on_sc_b_n_m - cmd;
        for (std::size_t i = 0; i < specs.size(); ++i) {
            const double ell_i = (hw[i] >= specs[i].h_max_n_m_s) ? 0.0 : -specs[i].max_torque_n_m;
            const double hi_i = (hw[i] <= specs[i].h_min_n_m_s) ? 0.0 : specs[i].max_torque_n_m;
            const double t_i = res.wheel_torque_cmds_n_m[i];
            const Vec3 a_i = specs[i].spin_axis_b / specs[i].spin_axis_b.norm();
            const double g_i = a_i.dot(grad_r);
            expect_true(t_i >= ell_i && t_i <= hi_i, label);
            if (ell_i >= hi_i) {
                continue;
            }
            if (t_i <= ell_i + 1e-12 * scale) {
                expect_true(g_i >= -1e-9 * scale, label);
            } else if (t_i >= hi_i - 1e-12 * scale) {
                expect_true(g_i <= 1e-9 * scale, label);
            } else {
                expect_true(std::abs(g_i) <= 1e-9 * scale, label);
            }
        }
    };

    const std::vector<ReactionWheelSpec> rel_wheels{
        ReactionWheelSpec::symmetric("rw0", {0.4111903573134044, 0.9086989470648488, -0.07203272628264111}, 0.5423028250089614, 100.0),
        ReactionWheelSpec::symmetric("rw1", {-0.5703014365665822, -0.746006198247841, -0.3438473842068535}, 0.3245906282440801, 100.0),
        ReactionWheelSpec::symmetric("rw2", {-0.3040774166985312, -0.2505382187878788, -0.9191123574300069}, 0.1776128866525796, 100.0),
        ReactionWheelSpec::symmetric("rw3", {-0.5784968618422462, 0.8152494750989531, -0.026639710763341328}, 2.1831543948959107, 100.0),
    };
    const Vec3 cmd_rel{1.3367620465346877, -0.6797391034262988, 2.104252716853894};
    const std::vector<double> hw_rel(4, 0.0);
    const auto alloc_rel =
        warpcad::physics::allocate_reaction_wheel_torque(rel_wheels, hw_rel, cmd_rel);
    expect_true(alloc_rel.ok && alloc_rel.any_torque_saturated && alloc_rel.allocation_saturated,
                "4-wheel skewed release case ok and saturated");
    expect_near(alloc_rel.residual_torque_b_n_m.norm(), 1.809504629360609, 1e-10,
                "4-wheel skewed release case global min residual");
    check_kkt(rel_wheels, hw_rel, cmd_rel, alloc_rel, "4-wheel skewed release kkt");
    check_kkt(pyramid, h_zero, cmd_over, alloc_over, "pyramid over-capacity kkt");
    check_kkt(parallel, {-10.0, 0.0}, {2.5, 0.0, 0.0}, alloc_par_sat, "parallel sat kkt");
    check_kkt(cex_wheels, {0.0, 0.0, 0.0}, cmd_cex, alloc_cex, "3-wheel counterexample kkt");

    // 8. extreme magnitude overflow guards (mirrors rcs allocator contract)
    const auto alloc_huge = warpcad::physics::allocate_reaction_wheel_torque(
        {}, {}, {1.0e308, 1.0e308, 1.0e308});
    expect_true(alloc_huge.ok && alloc_huge.allocation_saturated,
                "rwa empty huge representable command saturated");
    const auto alloc_ovf = warpcad::physics::allocate_reaction_wheel_torque(
        {}, {}, {1.5e308, 1.5e308, 1.5e308});
    expect_true(!alloc_ovf.ok && alloc_ovf.status == warpcad::physics::ActuatorStatus::NumericalError,
                "rwa overflow command magnitude rejected");
}

} // namespace

int main() {
    test_state_dimension_and_determinism();
    test_torque_free_constant_inertia_rwa();
    test_pd_attitude_control_driving_rwa();
    test_general_rwa_allocation_and_residual();
    test_coupled_variable_mass_burn_finite_area_and_idot();
    test_coupled_orbital_perturbations();
    test_rcs_allocation_coupled_variable_mass();
    test_rk45_rtol_convergence();
    test_failure_and_edge_handling();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_phase4_coupled\n";
    return EXIT_SUCCESS;
}
