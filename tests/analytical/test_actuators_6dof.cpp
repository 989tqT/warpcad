#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "core/units/si_units.hpp"
#include "physics/actuators/pd_attitude_controller.hpp"
#include "physics/actuators/rcs_allocator.hpp"
#include "physics/actuators/reaction_wheel.hpp"
#include "physics/dynamics/actuated_rigid_body_state.hpp"
#include "physics/dynamics/control_volume_rotational.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

namespace {

namespace phys = warpcad::physics;
using warpcad::math::Mat3;
using warpcad::math::Quat;
using warpcad::math::Vec3;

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
                  << " (abs_tol=" << abs_tol << ")\n";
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
                  << " (rel_err=" << rel << ", rel_tol=" << rel_tol << ")\n";
        ++g_failures;
    }
}

Quat add_q(const Quat& a, const Quat& b, double s) {
    return {a.w + b.w * s, a.x + b.x * s, a.y + b.y * s, a.z + b.z * s};
}

void test_actuated_state_vector_space() {
    phys::ActuatedRigidBodyState a;
    a.r_cm_i = {1.0, 2.0, 3.0};
    a.v_cm_i = {4.0, 5.0, 6.0};
    a.q_bi = Quat::identity();
    a.omega_b = {0.1, 0.2, 0.3};
    a.tank_masses_kg = {10.0, 20.0};
    a.wheel_momenta_n_m_s = {1.0, -2.0, 3.0};

    expect_true(a.dimension() == 18, "actuated state dimension 13 + 2 + 3 = 18");
    expect_true(a.is_finite() && a.has_non_negative_tanks(), "actuated state valid");
    expect_near(a.total_propellant_mass_kg(), 30.0, 0.0, "total propellant mass");
    expect_near(a.at(13), 10.0, 0.0, "at tank 0");
    expect_near(a.at(16), -2.0, 0.0, "at wheel 1");

    const auto c = a + 2.0 * a;
    expect_near(c.r_cm_i.x, 3.0, 0.0, "state vector add/scale r");
    expect_near(c.wheel_momenta_n_m_s[2], 9.0, 0.0, "state vector add/scale wheel");
    const auto d = c - a;
    expect_near(d.tank_masses_kg[1], 40.0, 0.0, "state vector sub tank");

    // overflow guard on total_propellant_mass_kg
    phys::ActuatedRigidBodyState ovf = a;
    ovf.tank_masses_kg = {std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
    bool threw = false;
    try {
        (void)ovf.total_propellant_mass_kg();
    } catch (const std::overflow_error&) {
        threw = true;
    }
    expect_true(threw, "propellant sum overflow throws");
}

void test_vector_4b_reaction_wheels_and_gyro_coupling() {
    const Mat3 i_sc = Mat3::diagonal(200.0, 300.0, 400.0);
    const std::vector<phys::ReactionWheelSpec> wheels{
        phys::ReactionWheelSpec::symmetric("rw_x", {1.0, 0.0, 0.0}, 0.2, 5.0),
        phys::ReactionWheelSpec::symmetric("rw_y", {0.0, 1.0, 0.0}, 0.2, 5.0),
        phys::ReactionWheelSpec::symmetric("rw_z", {0.0, 0.0, 1.0}, 0.2, 5.0),
    };

    // collinear exchange: tau_rw_z = +0.2 N*m for 10 s -> omega_z = 0.005, h_w_z = -2.0, L_sys = 0
    std::vector<double> hw{0.0, 0.0, 0.0};
    Vec3 w{0.0, 0.0, 0.0};
    const std::vector<double> cmd{0.0, 0.0, 0.2};
    const double h = 0.1;
    for (int k = 0; k < 100; ++k) {
        const auto ag = phys::aggregate_reaction_wheels(wheels, hw, cmd);
        expect_true(ag.ok, "collinear rw aggregate ok");
        phys::ControlVolumeRotationalInput in;
        in.i_cm_b = i_sc;
        in.omega_b = w;
        in.wheel_momentum_b_n_m_s = ag.h_w_total_b_n_m_s;
        in.tau_rw_b = ag.tau_rw_on_sc_b_n_m;
        const auto r = phys::evaluate_control_volume_omega_dot(in);
        expect_true(r.ok, "collinear rw eval ok");
        w += r.omega_dot_b * h;
        for (std::size_t i = 0; i < 3; ++i) hw[i] += ag.h_dot_n_m_s_per_s[i] * h;
    }
    expect_rel_near(w.z, 0.005, 1e-13, "4b collinear omega_z(10)");
    expect_rel_near(hw[2], -2.0, 1e-13, "4b collinear h_w_z(10)");
    expect_near(i_sc(2, 2) * w.z + hw[2], 0.0, 1e-14, "4b collinear L_sys_z conserved");

    // non-collinear gyroscopic coupling: H_w = (0, 0, 5), w0 = (0.1, 0, 0), zero motor/ext torque
    const std::vector<double> hw_gyro{0.0, 0.0, 5.0};
    const std::vector<double> cmd_zero{0.0, 0.0, 0.0};
    Quat q = Quat::from_axis_angle({0.3, -0.4, 0.8}, 0.5);
    w = {0.1, 0.0, 0.0};
    const Vec3 l_sys_i0 = q.rotate(i_sc * w + Vec3{0.0, 0.0, 5.0});

    auto eval_gyro = [&](const Quat& qt, const Vec3& wt) {
        const auto ag = phys::aggregate_reaction_wheels(wheels, hw_gyro, cmd_zero);
        phys::ControlVolumeRotationalInput in;
        in.i_cm_b = i_sc;
        in.omega_b = wt;
        in.wheel_momentum_b_n_m_s = ag.h_w_total_b_n_m_s;
        const auto r = phys::evaluate_control_volume_omega_dot(in);
        expect_true(r.ok, "gyro eval ok");
        return std::pair<Quat, Vec3>{qt.derivative_from_body_omega(wt), r.omega_dot_b};
    };

    const auto [dq0, dw0] = eval_gyro(q, w);
    (void)dq0;
    expect_near(dw0.x, 0.0, 1e-16, "4b gyro w_dot_x(0) = 0");
    expect_rel_near(dw0.y, 0.001666666666666667, 1e-14, "4b gyro w_dot_y(0) exact");
    expect_near(dw0.z, 0.0, 1e-16, "4b gyro w_dot_z(0) = 0");

    // rk4 integrate 20 s and verify inertial total angular momentum conserved
    const double dt = 0.05;
    for (int k = 0; k < 400; ++k) {
        const auto [dq1, dw1] = eval_gyro(q, w);
        const auto [dq2, dw2] = eval_gyro(add_q(q, dq1, 0.5 * dt), w + dw1 * (0.5 * dt));
        const auto [dq3, dw3] = eval_gyro(add_q(q, dq2, 0.5 * dt), w + dw2 * (0.5 * dt));
        const auto [dq4, dw4] = eval_gyro(add_q(q, dq3, dt), w + dw3 * dt);
        q = Quat{
            q.w + (dt / 6.0) * (dq1.w + 2.0 * dq2.w + 2.0 * dq3.w + dq4.w),
            q.x + (dt / 6.0) * (dq1.x + 2.0 * dq2.x + 2.0 * dq3.x + dq4.x),
            q.y + (dt / 6.0) * (dq1.y + 2.0 * dq2.y + 2.0 * dq3.y + dq4.y),
            q.z + (dt / 6.0) * (dq1.z + 2.0 * dq2.z + 2.0 * dq3.z + dq4.z),
        }.normalized();
        w += (dw1 + dw2 * 2.0 + dw3 * 2.0 + dw4) * (dt / 6.0);
    }
    const Vec3 l_sys_i1 = q.rotate(i_sc * w + Vec3{0.0, 0.0, 5.0});
    const double dl_rel = (l_sys_i1 - l_sys_i0).norm() / l_sys_i0.norm();
    std::cout << "Vector 4B gyro dL_sys_rel=" << dl_rel << "\n";
    expect_true(dl_rel <= 1e-11, "4b gyro total inertial angular momentum conserved");

    // asymmetric bounds [-2, +5]: torque saturation & momentum boundary clamping
    const phys::ReactionWheelSpec asym{"rw_a", {0.0, 0.0, 1.0}, 0.2, -2.0, 5.0};
    const auto sat_hi = phys::evaluate_reaction_wheel(asym, 5.0, -0.5); // h_dot > 0 blocked at h_max
    expect_true(sat_hi.ok && sat_hi.torque_saturated && sat_hi.momentum_saturated &&
                    sat_hi.tau_eff_on_sc_n_m == 0.0 && sat_hi.h_dot_n_m_s_per_s == 0.0,
                "4b upper momentum limit blocks further charge");
    const auto desat_hi = phys::evaluate_reaction_wheel(asym, 5.0, +0.5); // h_dot < 0 allowed
    expect_true(desat_hi.ok && desat_hi.torque_saturated && !desat_hi.momentum_saturated &&
                    desat_hi.tau_eff_on_sc_n_m == 0.2 && desat_hi.h_dot_n_m_s_per_s == -0.2,
                "4b upper momentum limit allows desaturation");
    const auto sat_lo = phys::evaluate_reaction_wheel(asym, -2.0, +0.1); // h_dot < 0 blocked at h_min
    expect_true(sat_lo.ok && !sat_lo.torque_saturated && sat_lo.momentum_saturated &&
                    sat_lo.tau_eff_on_sc_n_m == 0.0,
                "4b lower asymmetric momentum limit blocks discharge");

    // validation guards
    expect_true(phys::evaluate_reaction_wheel(asym, 5.1, 0.0).status ==
                    phys::ActuatorStatus::InvalidInput,
                "reject momentum outside [h_min, h_max]");
    expect_true(phys::evaluate_reaction_wheel(asym, std::numeric_limits<double>::quiet_NaN(), 0.0).status ==
                    phys::ActuatorStatus::NumericalError,
                "reject nan momentum");
    expect_true(phys::aggregate_reaction_wheels({asym, asym}, {0.0, 0.0}, {0.0, 0.0}).status ==
                    phys::ActuatorStatus::InvalidInput,
                "reject duplicate wheel id");
    expect_true(!phys::wheels_within_bounds({asym}, {-2.1}), "wheels_within_bounds rejects below h_min");
    expect_true(phys::wheels_within_bounds({asym}, {5.0}), "wheels_within_bounds accepts boundary");
}

void test_vector_4c_pd_attitude_controller() {
    phys::PdAttitudeConfig cfg;
    cfg.kp_n_m = {8.0, 8.0, 8.0};
    cfg.kd_n_m_s_rad = {20.0, 20.0, 20.0};

    const Quat q_des = Quat::from_axis_angle({0.2, 0.5, -0.3}, 0.7);
    const Quat q_bi = Quat::from_axis_angle({-0.6, 0.1, 0.8}, 1.9);
    const Quat q_bi_neg{-q_bi.w, -q_bi.x, -q_bi.y, -q_bi.z};
    const Vec3 w_b{0.05, -0.02, 0.03};

    // double-cover invariance
    const auto o1 = phys::evaluate_pd_attitude_control(cfg, q_des, q_bi, w_b);
    const auto o2 = phys::evaluate_pd_attitude_control(cfg, q_des, q_bi_neg, w_b);
    expect_true(o1.ok && o2.ok, "4c double cover eval ok");
    expect_near((o1.tau_cmd_b_n_m - o2.tau_cmd_b_n_m).norm(), 0.0, 1e-15,
                "4c q_bi and -q_bi yield identical torque");

    // exact 180-deg rotation tie-break
    const Quat q_180_a = q_des * Quat{0.0, 0.0, -1.0, 0.0};
    const Quat q_180_b{-q_180_a.w, -q_180_a.x, -q_180_a.y, -q_180_a.z};
    const auto r180_a = phys::evaluate_pd_attitude_control(cfg, q_des, q_180_a, {});
    const auto r180_b = phys::evaluate_pd_attitude_control(cfg, q_des, q_180_b, {});
    expect_true(r180_a.ok && r180_b.ok, "4c exact 180 deg ok");
    expect_near((r180_a.tau_cmd_b_n_m - r180_b.tau_cmd_b_n_m).norm(), 0.0, 1e-15,
                "4c exact 180 deg tie-break deterministic for q and -q");

    // explicit desired angular-rate frame transforms into f_cm
    const Quat q_d_test = Quat::from_axis_angle({0.0, 0.0, 1.0}, warpcad::units::kPi * 0.5);
    const Quat q_b_test = Quat::from_axis_angle({0.0, 0.0, 1.0}, warpcad::units::kPi);
    const Vec3 w_des_i{1.0, 0.0, 0.0};   // +x in inertial -> -x in b (180 deg z)
    const Vec3 w_des_d{0.0, -1.0, 0.0};  // same physical vector in d (+90 deg z -> -y maps to +x in i)
    const auto fi = phys::evaluate_pd_attitude_control(
        cfg, q_d_test, q_b_test, {}, w_des_i, phys::DesiredRateFrame::Inertial);
    const auto fd = phys::evaluate_pd_attitude_control(
        cfg, q_d_test, q_b_test, {}, w_des_d, phys::DesiredRateFrame::DesiredBody);
    const auto fb = phys::evaluate_pd_attitude_control(
        cfg, q_d_test, q_b_test, {}, {-1.0, 0.0, 0.0}, phys::DesiredRateFrame::BodyFcm);
    expect_true(fi.ok && fd.ok && fb.ok, "4c frame transforms ok");
    expect_near((fi.omega_des_b_rad_s - Vec3{-1.0, 0.0, 0.0}).norm(), 0.0, 1e-15,
                "4c inertial omega_des transformed to f_cm");
    expect_near((fd.omega_des_b_rad_s - Vec3{-1.0, 0.0, 0.0}).norm(), 0.0, 1e-15,
                "4c desired-body omega_des transformed to f_cm");
    expect_near((fi.tau_cmd_b_n_m - fd.tau_cmd_b_n_m).norm(), 0.0, 1e-14,
                "4c inertial and desired-body produce identical torque");
    expect_near((fi.tau_cmd_b_n_m - fb.tau_cmd_b_n_m).norm(), 0.0, 1e-14,
                "4c body-fcm and inertial produce identical torque");

    // norm-preserving torque clamp
    phys::PdAttitudeConfig sat_cfg = cfg;
    sat_cfg.max_torque_norm_n_m = 2.0;
    const auto os = phys::evaluate_pd_attitude_control(sat_cfg, q_des, q_bi, w_b);
    expect_true(os.ok && os.saturated, "4c torque saturation flagged");
    expect_rel_near(os.tau_cmd_b_n_m.norm(), 2.0, 1e-15, "4c clamped torque norm");
    expect_rel_near(os.tau_cmd_b_n_m.normalized().dot(o1.tau_cmd_b_n_m.normalized()), 1.0, 1e-15,
                    "4c torque clamp preserves direction");

    // closed-loop lyapunov convergence with nonzero stored wheel momentum
    const Mat3 i_cm = Mat3::diagonal(200.0, 300.0, 400.0);
    const Vec3 h_w{0.0, 0.0, 4.0};
    Quat q = Quat::from_axis_angle({0.4, -0.5, 0.7}, 2.4);
    Vec3 w{0.04, -0.03, 0.02};
    auto lyap = [&](const Quat& qt, const Vec3& wt) {
        const Quat qe = phys::canonical_shortest_arc_quat((q_des.conjugate() * qt).normalized());
        return 2.0 * cfg.kp_n_m.x * (1.0 - std::abs(qe.w)) + 0.5 * wt.dot(i_cm * wt);
    };
    double v_prev = lyap(q, w);
    const double dt = 0.1;
    auto eval_cl = [&](const Quat& qt, const Vec3& wt) {
        const auto pd = phys::evaluate_pd_attitude_control(cfg, q_des, qt, wt);
        phys::ControlVolumeRotationalInput in;
        in.i_cm_b = i_cm;
        in.omega_b = wt;
        in.wheel_momentum_b_n_m_s = h_w;
        in.tau_ext_b = pd.tau_cmd_b_n_m;
        const auto r = phys::evaluate_control_volume_omega_dot(in);
        return std::pair<Quat, Vec3>{qt.derivative_from_body_omega(wt), r.omega_dot_b};
    };
    bool non_increasing = true;
    for (int k = 0; k < 4800; ++k) { // 480 s
        const auto [dq1, dw1] = eval_cl(q, w);
        const auto [dq2, dw2] = eval_cl(add_q(q, dq1, 0.5 * dt), w + dw1 * (0.5 * dt));
        const auto [dq3, dw3] = eval_cl(add_q(q, dq2, 0.5 * dt), w + dw2 * (0.5 * dt));
        const auto [dq4, dw4] = eval_cl(add_q(q, dq3, dt), w + dw3 * dt);
        q = Quat{
            q.w + (dt / 6.0) * (dq1.w + 2.0 * dq2.w + 2.0 * dq3.w + dq4.w),
            q.x + (dt / 6.0) * (dq1.x + 2.0 * dq2.x + 2.0 * dq3.x + dq4.x),
            q.y + (dt / 6.0) * (dq1.y + 2.0 * dq2.y + 2.0 * dq3.y + dq4.y),
            q.z + (dt / 6.0) * (dq1.z + 2.0 * dq2.z + 2.0 * dq3.z + dq4.z),
        }.normalized();
        w += (dw1 + dw2 * 2.0 + dw3 * 2.0 + dw4) * (dt / 6.0);
        const double v_now = lyap(q, w);
        if (v_now > v_prev + 1e-11) {
            non_increasing = false;
        }
        v_prev = v_now;
    }
    const double err_rad = q.angular_error_rad(q_des);
    std::cout << "Vector 4C closed-loop err_rad=" << err_rad << " V_end=" << v_prev << "\n";
    expect_true(non_increasing, "4c lyapunov energy non-increasing with nonzero h_w");
    expect_true(err_rad < 1e-3, "4c attitude converges toward q_des");

    // validation guards
    phys::PdAttitudeConfig neg_g = cfg;
    neg_g.kp_n_m.x = -1.0;
    expect_true(phys::evaluate_pd_attitude_control(neg_g, q_des, q_bi, {}).status ==
                    phys::ActuatorStatus::InvalidInput,
                "reject negative pd gain");
    expect_true(phys::evaluate_pd_attitude_control(cfg, {0.0, 0.0, 0.0, 0.0}, q_bi, {}).status ==
                    phys::ActuatorStatus::NumericalError,
                "reject zero q_des");
}

void test_rcs_thruster_group_allocator() {
    // pure-couple pair for +z torque: t0 at (+1, 0, 0) pushing +y, t1 at (-1, 0, 0) pushing -y
    // each produces (0, 0, +10) N*m; combined force = 0
    const std::vector<phys::RcsThrusterSpec> rcs{
        {"pz_a", {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 10.0, 220.0, 0},
        {"pz_b", {-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, 10.0, 220.0, 0},
        {"nz_a", {1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, 10.0, 220.0, 1},
        {"nz_b", {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 10.0, 220.0, 1},
    };
    const std::vector<double> tanks{5.0, 5.0};

    const auto a1 = phys::allocate_rcs_torque(rcs, {0.0, 0.0, 0.0}, {0.0, 0.0, 8.0}, tanks);
    expect_true(a1.ok && !a1.saturated, "rcs pure couple exact ok");
    expect_near(a1.total_force_b_n.norm(), 0.0, 1e-15, "rcs pure couple zero net force");
    expect_near((a1.total_torque_b_n_m - Vec3{0.0, 0.0, 8.0}).norm(), 0.0, 1e-14,
                "rcs pure couple exact torque");
    expect_near(a1.thrusters[0].throttle, 0.4, 1e-15, "rcs thruster 0 throttle 0.4");
    expect_near(a1.thrusters[2].throttle, 0.0, 0.0, "opposing thruster idle");
    const double exp_mdot_tank0 = (2.0 * 0.4 * 10.0) / (220.0 * warpcad::units::kStandardGravity);
    expect_rel_near(a1.tank_mass_outflow_kg_s[0], exp_mdot_tank0, 1e-15, "rcs tank 0 outflow exact");
    expect_near(a1.tank_mass_outflow_kg_s[1], 0.0, 0.0, "rcs tank 1 idle outflow zero");

    // over-command saturates cleanly
    const auto a_sat = phys::allocate_rcs_torque(rcs, {0.0, 0.0, 0.0}, {0.0, 0.0, 30.0}, tanks);
    expect_true(a_sat.ok && a_sat.saturated, "rcs over-command saturated");
    expect_near(a_sat.total_torque_b_n_m.z, 20.0, 1e-14, "rcs over-command clamped torque");
    expect_near(a_sat.residual_torque_b_n_m.z, 10.0, 1e-14, "rcs over-command residual");

    // empty tank produces zero allocation and flags saturation
    const auto a_empty = phys::allocate_rcs_torque(rcs, {0.0, 0.0, 0.0}, {0.0, 0.0, 8.0}, {0.0, 5.0});
    expect_true(a_empty.ok && a_empty.saturated && a_empty.total_torque_b_n_m.norm() == 0.0,
                "rcs empty tank gives zero torque and flags saturated");

    // validation guards
    expect_true(phys::allocate_rcs_torque({rcs[0], rcs[0]}, {}, {}, tanks).status ==
                    phys::ActuatorStatus::InvalidInput,
                "rcs reject duplicate id");
    expect_true(phys::allocate_rcs_torque(rcs, {}, {}, {5.0}).status ==
                    phys::ActuatorStatus::InvalidInput,
                "rcs reject out-of-range tank index");
    expect_true(phys::allocate_rcs_torque(rcs, {}, {}, {-1.0, 5.0}).status ==
                    phys::ActuatorStatus::InvalidInput,
                "rcs reject negative tank mass");
    expect_true(phys::allocate_rcs_torque(
                    rcs, {}, {std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0}, tanks).status ==
                    phys::ActuatorStatus::NumericalError,
                "rcs reject nan command torque");

    // cross-coupled multi-axis thruster exposes residual and flags saturated
    const std::vector<phys::RcsThrusterSpec> coupled{
        {"c0", {1.0, 0.0, 0.0}, {0.0, 1.0, 1.0}, 10.0, 220.0, 0}, // torque = (0, -7.07, +7.07)
    };
    const auto a_cpl = phys::allocate_rcs_torque(coupled, {0.0, 0.0, 0.0}, {0.0, 0.0, 5.0}, {5.0});
    expect_true(a_cpl.ok && a_cpl.saturated && a_cpl.residual_torque_b_n_m.norm() > 1.0,
                "rcs cross-coupled thruster flags saturated with nonzero residual");

    // overflow regressions: mdot_e overflow, tank outflow sum overflow, torque-capacity overflow
    const std::vector<phys::RcsThrusterSpec> mdot_ovf{
        {"m0", {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 1.0e100, 1.0e-250, 0},
    };
    expect_true(phys::allocate_rcs_torque(mdot_ovf, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0e99}, {5.0}).status ==
                    phys::ActuatorStatus::NumericalError,
                "rcs reject mass outflow overflow");

    const std::vector<phys::RcsThrusterSpec> cap_ovf{
        {"k0", {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 1.0e200, 1.0e200, 0},
    };
    expect_true(phys::allocate_rcs_torque(cap_ovf, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {5.0}).status ==
                    phys::ActuatorStatus::NumericalError,
                "rcs reject torque-squared capacity overflow");

    const std::vector<phys::RcsThrusterSpec> tank_sum_ovf{
        {"s0", {1.0e-160, 0.0, 0.0}, {0.0, 1.0, 0.0}, 1.0e150, 1.0e-159, 0},
        {"s1", {1.0e-160, 0.0, 0.0}, {0.0, 1.0, 0.0}, 1.0e150, 1.0e-159, 0},
    };
    // each thruster yields unit_torque = 1e-10 (cap_sq finite), mdot_e ~ 1e308 (sum overflows)
    expect_true(phys::allocate_rcs_torque(
                    tank_sum_ovf, {0.0, 0.0, 0.0}, {0.0, 0.0, 2.0e-10}, {5.0}).status ==
                    phys::ActuatorStatus::NumericalError,
                "rcs reject summed tank mass outflow overflow");

    // {1e308, 1e308, 1e308} has true magnitude ~1.732e308 < DBL_MAX:
    // std::hypot avoids squaring overflow so empty thrusters correctly report saturated=true
    const auto a_big_ok = phys::allocate_rcs_torque(
        {}, {0.0, 0.0, 0.0}, {1.0e308, 1.0e308, 1.0e308}, {});
    expect_true(a_big_ok.ok && a_big_ok.saturated,
                "rcs {1e308,1e308,1e308} with no thrusters reports saturated=true");

    // {1.5e308, 1.5e308, 1.5e308} has true magnitude ~2.598e308 > DBL_MAX -> NumericalError
    expect_true(phys::allocate_rcs_torque(
                    {}, {0.0, 0.0, 0.0}, {1.5e308, 1.5e308, 1.5e308}, {}).status ==
                    phys::ActuatorStatus::NumericalError,
                "rcs reject finite command with non-finite magnitude");
}

} // namespace

int main() {
    test_actuated_state_vector_space();
    test_vector_4b_reaction_wheels_and_gyro_coupling();
    test_vector_4c_pd_attitude_controller();
    test_rcs_thruster_group_allocator();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_actuators_6dof\n";
    return EXIT_SUCCESS;
}
