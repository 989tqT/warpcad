#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "physics/dynamics/control_volume_rotational.hpp"
#include "physics/dynamics/rigid_body_state.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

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

void test_point_exit_paired_mass_removal_and_limits() {
    // vector 4a point-exit paired mass removal: I_d=100, m0=50, mdot_e=0.5, r_t=1, r_e=2, w0=0.1, t=40
    const double i_d = 100.0;
    const double m0 = 50.0;
    const double mdot_e = 0.5;
    const double r_t = 1.0;
    const double r_e = 2.0;
    const double t_end = 40.0;
    const int steps = 400;
    const double h = t_end / static_cast<double>(steps);

    auto rhs_w = [&](double t, double w) -> double {
        const double m = m0 - mdot_e * t;
        const double i_zz = i_d + m * r_t * r_t;
        const double i_dot_zz = -mdot_e * r_t * r_t;
        phys::ControlVolumeRotationalInput in;
        in.i_cm_b = Mat3::diagonal(100.0, 100.0, i_zz);
        in.i_dot_cm_b = Mat3::diagonal(0.0, 0.0, i_dot_zz);
        in.omega_b = {0.0, 0.0, w};
        in.nozzles = {{{r_e, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0.0, mdot_e}};
        const auto res = phys::evaluate_control_volume_omega_dot(in);
        expect_true(res.ok && res.uses_point_exit_approx && res.has_active_outflow &&
                        res.spin_angular_momentum_tag == phys::ConservationTag::DiagnosticOnly,
                    "4a point-exit eval ok and tagged diagnostic");
        return res.omega_dot_b.z;
    };

    double w = 0.1;
    for (int k = 0; k < steps; ++k) {
        const double tk = k * h;
        const double k1 = rhs_w(tk, w);
        const double k2 = rhs_w(tk + 0.5 * h, w + 0.5 * h * k1);
        const double k3 = rhs_w(tk + 0.5 * h, w + 0.5 * h * k2);
        const double k4 = rhs_w(tk + h, w + h * k3);
        w += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    expect_rel_near(w, 0.06509629629629630, 1e-12, "4a point-exit paired removal omega(40)");

    // pure jet-damping limit: constant I = 100, r_e = 2, R_N = 0
    double w_pure = 0.1;
    for (int k = 0; k < steps; ++k) {
        auto eval = [&](double ww) {
            phys::ControlVolumeRotationalInput in;
            in.i_cm_b = Mat3::diagonal(100.0, 100.0, 100.0);
            in.omega_b = {0.0, 0.0, ww};
            in.nozzles = {{{2.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0.0, 0.5}};
            return phys::evaluate_control_volume_omega_dot(in).omega_dot_b.z;
        };
        const double k1 = eval(w_pure);
        const double k2 = eval(w_pure + 0.5 * h * k1);
        const double k3 = eval(w_pure + 0.5 * h * k2);
        const double k4 = eval(w_pure + h * k3);
        w_pure += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    expect_rel_near(w_pure, 0.04493289641172216, 1e-12, "4a pure jet damping omega(40)");

    // zero nozzle exit radius (mass dumped straight through com): I * w = const
    double w_com = 0.1;
    for (int k = 0; k < steps; ++k) {
        const double tk = k * h;
        auto eval = [&](double tt, double ww) {
            const double i_zz = i_d + (m0 - mdot_e * tt) * r_t * r_t;
            phys::ControlVolumeRotationalInput in;
            in.i_cm_b = Mat3::diagonal(100.0, 100.0, i_zz);
            in.i_dot_cm_b = Mat3::diagonal(0.0, 0.0, -mdot_e * r_t * r_t);
            in.omega_b = {0.0, 0.0, ww};
            in.nozzles = {{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0.0, mdot_e}};
            return phys::evaluate_control_volume_omega_dot(in).omega_dot_b.z;
        };
        const double k1 = eval(tk, w_com);
        const double k2 = eval(tk + 0.5 * h, w_com + 0.5 * h * k1);
        const double k3 = eval(tk + 0.5 * h, w_com + 0.5 * h * k2);
        const double k4 = eval(tk + h, w_com + h * k3);
        w_com += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    const double i0 = i_d + m0 * r_t * r_t;
    const double i_end = i_d + (m0 - mdot_e * t_end) * r_t * r_t;
    expect_rel_near(i_end * w_com, i0 * 0.1, 1e-12, "4a zero-nozzle-radius I*w conserved");
}

void test_finite_area_circular_nozzle_tensor_and_damping() {
    // axis-1 nozzle: ell=2.0, R_N=0.8 -> diag(R_N^2/2, ell^2 + R_N^2/4, ell^2 + R_N^2/4) = diag(0.32, 4.16, 4.16)
    const phys::NozzleExitFluxSpec noz{{2.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0.8, 0.5};
    const auto nt = phys::compute_nozzle_exit_tensor(noz, {0.0, 0.0, 0.0});
    expect_true(nt.ok && nt.model_kind == phys::NozzleModelKind::UniformCircularFiniteArea,
                "finite-area model kind");
    expect_rel_near(nt.j_nozzle_m2(0, 0), 0.32, 1e-15, "j_nozzle xx = R_N^2/2");
    expect_rel_near(nt.j_nozzle_m2(1, 1), 4.16, 1e-15, "j_nozzle yy = ell^2 + R_N^2/4");
    expect_rel_near(nt.j_nozzle_m2(2, 2), 4.16, 1e-15, "j_nozzle zz = ell^2 + R_N^2/4");
    expect_near(nt.j_nozzle_m2(0, 1), 0.0, 1e-16, "j_nozzle off-diagonal zero");

    // tilted unit axis preserves trace(j_area) = R_N^2 = 0.64
    const phys::NozzleExitFluxSpec tilted{{0.0, 0.0, 0.0}, {3.0, 4.0, 0.0}, 0.8, 0.5};
    const auto ntt = phys::compute_nozzle_exit_tensor(tilted, {0.0, 0.0, 0.0});
    expect_true(ntt.ok, "tilted non-unit axis normalized cleanly");
    const double tr = ntt.j_nozzle_m2(0, 0) + ntt.j_nozzle_m2(1, 1) + ntt.j_nozzle_m2(2, 2);
    expect_rel_near(tr, 0.64, 1e-15, "tilted j_area trace invariant = R_N^2");

    // finite-area transverse (Izz=100, w0=0.1) and axial spin (Ixx=20, w0=0.5) exponential decay
    const int steps = 400;
    const double t_end = 40.0;
    const double h = t_end / static_cast<double>(steps);
    double wz = 0.1;
    double wx = 0.5;
    for (int k = 0; k < steps; ++k) {
        auto eval_z = [&](double ww) {
            phys::ControlVolumeRotationalInput in;
            in.i_cm_b = Mat3::diagonal(20.0, 100.0, 100.0);
            in.omega_b = {0.0, 0.0, ww};
            in.nozzles = {noz};
            const auto r = phys::evaluate_control_volume_omega_dot(in);
            expect_true(r.ok && !r.uses_point_exit_approx, "finite-area flag clear");
            return r.omega_dot_b.z;
        };
        auto eval_x = [&](double ww) {
            phys::ControlVolumeRotationalInput in;
            in.i_cm_b = Mat3::diagonal(20.0, 100.0, 100.0);
            in.omega_b = {ww, 0.0, 0.0};
            in.nozzles = {noz};
            return phys::evaluate_control_volume_omega_dot(in).omega_dot_b.x;
        };
        const double kz1 = eval_z(wz);
        const double kz2 = eval_z(wz + 0.5 * h * kz1);
        const double kz3 = eval_z(wz + 0.5 * h * kz2);
        const double kz4 = eval_z(wz + h * kz3);
        wz += (h / 6.0) * (kz1 + 2.0 * kz2 + 2.0 * kz3 + kz4);

        const double kx1 = eval_x(wx);
        const double kx2 = eval_x(wx + 0.5 * h * kx1);
        const double kx3 = eval_x(wx + 0.5 * h * kx2);
        const double kx4 = eval_x(wx + h * kx3);
        wx += (h / 6.0) * (kx1 + 2.0 * kx2 + 2.0 * kx3 + kx4);
    }
    expect_rel_near(wz, 0.04351780592663567, 1e-12, "4a finite-area transverse omega_z(40)");
    expect_rel_near(wx, 0.3630745185368455, 1e-12, "4a finite-area axial omega_x(40)");
}

void test_acceptance_invariants_and_wheel_gyro() {
    const Mat3 i_cm = Mat3::diagonal(200.0, 300.0, 400.0);
    Mat3 i_inv{};
    expect_true(phys::validate_rigid_inertia(i_cm, i_inv), "valid diagonal inertia");

    // 1. zero mass flow recovers exact phase 2 rigid_body_omega_dot
    phys::ControlVolumeRotationalInput zflow;
    zflow.i_cm_b = i_cm;
    zflow.omega_b = {0.2, -0.3, 0.5};
    zflow.tau_ext_b = {1.0, -2.0, 0.5};
    zflow.nozzles = {{{2.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0.8, 0.0}};
    const auto r_zf = phys::evaluate_control_volume_omega_dot(zflow);
    const Vec3 wdot_p2 = phys::rigid_body_omega_dot(i_cm, i_inv, zflow.omega_b, zflow.tau_ext_b);
    expect_true(r_zf.ok && !r_zf.has_active_outflow &&
                    r_zf.flow_assumption == "quasi_steady_no_internal_swirl",
                "zero mass flow ok and flow_assumption exposed");
    expect_near((r_zf.omega_dot_b - wdot_p2).norm(), 0.0, 1e-16,
                "zero mass flow matches phase 2 euler");

    // 2. zero angular velocity zeroes velocity-dependent variable-mass terms
    phys::ControlVolumeRotationalInput zw;
    zw.i_cm_b = i_cm;
    zw.i_dot_cm_b = Mat3::diagonal(-1.0, -2.0, -3.0);
    zw.omega_b = {0.0, 0.0, 0.0};
    zw.nozzles = {{{2.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0.8, 0.5}};
    const auto r_zw = phys::evaluate_control_volume_omega_dot(zw);
    expect_true(r_zw.ok && r_zw.flux_torque_b.norm() == 0.0 &&
                    r_zw.inertia_rate_torque_b.norm() == 0.0 &&
                    r_zw.gyroscopic_torque_b.norm() == 0.0 &&
                    r_zw.omega_dot_b.norm() == 0.0,
                "zero omega zeroes all velocity-dependent variable-mass terms");

    // 3. paired inertia removal i_dot = -m_dot_e * j_nozzle, zero net applied torque -> w_dot = 0
    const phys::NozzleExitFluxSpec noz{{2.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0.8, 0.5};
    const auto nt = phys::compute_nozzle_exit_tensor(noz, {0.0, 0.0, 0.0});
    phys::ControlVolumeRotationalInput paired;
    paired.i_cm_b = Mat3::diagonal(100.0, 100.0, 100.0); // spherical -> w x (I w) = 0
    paired.i_dot_cm_b = nt.j_nozzle_m2 * (-noz.mass_outflow_kg_s);
    paired.omega_b = {0.3, -0.2, 0.4};
    paired.tau_thrust_b = {1.0, 0.0, 0.0};
    paired.tau_rw_b = {-0.6, 0.0, 0.0};
    paired.tau_ext_b = {-0.4, 0.0, 0.0}; // net applied torque = 0
    paired.nozzles = {noz};
    const auto r_paired = phys::evaluate_control_volume_omega_dot(paired);
    expect_true(r_paired.ok, "paired removal ok");
    expect_near(r_paired.net_applied_torque_b.norm(), 0.0, 1e-16, "paired net torque zero");
    expect_near(r_paired.omega_dot_b.norm(), 0.0, 1e-16, "paired removal gives w_dot = 0");

    // 4. stored wheel momentum gyroscopic input (vector 4b non-collinear initial acceleration)
    phys::ControlVolumeRotationalInput rw;
    rw.i_cm_b = i_cm;
    rw.omega_b = {0.1, 0.0, 0.0};
    rw.wheel_momentum_b_n_m_s = {0.0, 0.0, 5.0};
    const auto r_rw = phys::evaluate_control_volume_omega_dot(rw);
    expect_true(r_rw.ok && r_rw.spin_angular_momentum_tag == phys::ConservationTag::DiagnosticOnly,
                "stored wheel momentum accepted and bus spin tagged diagnostic");
    expect_near(r_rw.omega_dot_b.x, 0.0, 1e-16, "rw gyro w_dot x = 0");
    expect_rel_near(r_rw.omega_dot_b.y, 0.001666666666666667, 1e-14, "rw gyro w_dot y exact");
    expect_near(r_rw.omega_dot_b.z, 0.0, 1e-16, "rw gyro w_dot z = 0");
}

void test_independent_inertial_angular_momentum_residual() {
    // 3d tumbling bus + physically consistent wheel state (h_w_dot = -tau_rw)
    // verifies total bus+wheel inertial balance using independent nozzle flux formula
    const double t_end = 5.0;
    const int steps = 500;
    const double h = t_end / static_cast<double>(steps);
    const Vec3 r_e{2.0, -0.1, 0.05};
    const Vec3 n_hat{1.0, 0.0, 0.0};
    const double r_n = 0.5;
    const double mdot_e = 0.4;
    const phys::NozzleExitFluxSpec noz{r_e, n_hat, r_n, mdot_e};
    const Mat3 i0 = Mat3::diagonal(120.0, 180.0, 240.0);
    const Mat3 i_dot = Mat3::diagonal(-0.2, -0.8, -1.0);
    const Vec3 h_w0{0.0, 0.0, 3.0};
    const Vec3 tau_thrust{0.2, -0.5, 0.1};
    const Vec3 tau_rw{0.1, 0.2, -0.3};
    const Vec3 tau_ext{-0.05, 0.15, 0.08};

    // independent flux torque formula (does not reuse compute_nozzle_exit_tensor or flux_torque_b)
    auto indep_flux_torque_b = [&](const Vec3& wt) -> Vec3 {
        const Vec3 f_point = r_e.cross(wt.cross(r_e));
        const Vec3 f_area = (wt + n_hat * n_hat.dot(wt)) * (0.25 * r_n * r_n);
        return (f_point + f_area) * mdot_e;
    };

    auto eval_all = [&](double t, const Quat& q, const Vec3& w) {
        phys::ControlVolumeRotationalInput in;
        in.i_cm_b = i0 + i_dot * t;
        in.i_dot_cm_b = i_dot;
        in.omega_b = w;
        in.wheel_momentum_b_n_m_s = h_w0 - tau_rw * t; // exact integral of h_w_dot = -tau_rw
        in.tau_thrust_b = tau_thrust;
        in.tau_rw_b = tau_rw;
        in.tau_ext_b = tau_ext;
        in.nozzles = {noz};
        const auto r = phys::evaluate_control_volume_omega_dot(in);
        expect_true(r.ok, "residual step eval ok");
        const Quat q_dot = q.derivative_from_body_omega(w);
        return std::pair<Quat, Vec3>{q_dot, r.omega_dot_b};
    };

    Quat q = Quat::from_axis_angle({0.2, -0.3, 0.9}, 0.4);
    Vec3 w{0.15, -0.08, 0.12};
    const Vec3 h_sys_i_start = q.rotate(i0 * w + h_w0);

    Vec3 int_flux_i{0.0, 0.0, 0.0};
    Vec3 int_tau_ext_i{0.0, 0.0, 0.0};

    // internal tau_rw cancels identically in total bus+wheel inertial angular-momentum balance
    auto accum_integrand = [&](const Quat& qt, const Vec3& wt) {
        return std::pair<Vec3, Vec3>{qt.rotate(indep_flux_torque_b(wt)),
                                     qt.rotate(tau_thrust + tau_ext)};
    };

    auto add_q = [](const Quat& a, const Quat& b, double s) {
        return Quat{a.w + b.w * s, a.x + b.x * s, a.y + b.y * s, a.z + b.z * s};
    };

    for (int k = 0; k < steps; ++k) {
        const double tk = k * h;
        const auto [dq1, dw1] = eval_all(tk, q, w);
        const Quat q2 = add_q(q, dq1, 0.5 * h);
        const Vec3 w2 = w + dw1 * (0.5 * h);
        const auto [dq2, dw2] = eval_all(tk + 0.5 * h, q2, w2);
        const Quat q3 = add_q(q, dq2, 0.5 * h);
        const Vec3 w3 = w + dw2 * (0.5 * h);
        const auto [dq3, dw3] = eval_all(tk + 0.5 * h, q3, w3);
        const Quat q4 = add_q(q, dq3, h);
        const Vec3 w4 = w + dw3 * h;
        const auto [dq4, dw4] = eval_all(tk + h, q4, w4);

        const auto [f1, t1] = accum_integrand(q, w);
        const auto [f2, t2] = accum_integrand(q2, w2);
        const auto [f3, t3] = accum_integrand(q3, w3);
        const auto [f4, t4] = accum_integrand(q4, w4);
        int_flux_i += (f1 + f2 * 2.0 + f3 * 2.0 + f4) * (h / 6.0);
        int_tau_ext_i += (t1 + t2 * 2.0 + t3 * 2.0 + t4) * (h / 6.0);

        q = Quat{
            q.w + (h / 6.0) * (dq1.w + 2.0 * dq2.w + 2.0 * dq3.w + dq4.w),
            q.x + (h / 6.0) * (dq1.x + 2.0 * dq2.x + 2.0 * dq3.x + dq4.x),
            q.y + (h / 6.0) * (dq1.y + 2.0 * dq2.y + 2.0 * dq3.y + dq4.y),
            q.z + (h / 6.0) * (dq1.z + 2.0 * dq2.z + 2.0 * dq3.z + dq4.z),
        }.normalized();
        w = w + (dw1 + dw2 * 2.0 + dw3 * 2.0 + dw4) * (h / 6.0);
    }

    const Vec3 h_w_end = h_w0 - tau_rw * t_end;
    const Vec3 h_sys_i_end = q.rotate((i0 + i_dot * t_end) * w + h_w_end);
    const Vec3 residual = (h_sys_i_end - h_sys_i_start) + int_flux_i - int_tau_ext_i;
    const double rel_res = residual.norm() / h_sys_i_start.norm();
    std::cout << "4A total bus+wheel inertial residual rel=" << rel_res << "\n";
    expect_true(rel_res <= 1e-11, "4a total bus+wheel angular-momentum residual <= 1e-11");
}

void test_validation_guards() {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    phys::ControlVolumeRotationalInput bad_i;
    bad_i.i_cm_b = Mat3::diagonal(-10.0, 100.0, 100.0);
    expect_true(phys::evaluate_control_volume_omega_dot(bad_i).status ==
                    phys::ControlVolumeStatus::NumericalError,
                "reject negative definite inertia");

    phys::ControlVolumeRotationalInput bad_idot;
    bad_idot.i_cm_b = Mat3::diagonal(100.0, 100.0, 100.0);
    bad_idot.i_dot_cm_b(0, 1) = 1.0; // asymmetric
    expect_true(phys::evaluate_control_volume_omega_dot(bad_idot).status ==
                    phys::ControlVolumeStatus::InvalidInput,
                "reject asymmetric i_dot_cm_b");

    phys::ControlVolumeRotationalInput bad_mdot;
    bad_mdot.i_cm_b = Mat3::diagonal(100.0, 100.0, 100.0);
    bad_mdot.nozzles = {{{1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0.0, -0.1}};
    expect_true(phys::evaluate_control_volume_omega_dot(bad_mdot).status ==
                    phys::ControlVolumeStatus::InvalidInput,
                "reject negative mass_outflow_kg_s");

    phys::NozzleExitFluxSpec bad_rad{{1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, -0.1, 0.5};
    expect_true(phys::compute_nozzle_exit_tensor(bad_rad, {}).status ==
                    phys::ControlVolumeStatus::InvalidInput,
                "reject negative exit_radius_m");

    phys::NozzleExitFluxSpec bad_axis{{1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0.5, 0.5};
    expect_true(phys::compute_nozzle_exit_tensor(bad_axis, {}).status ==
                    phys::ControlVolumeStatus::InvalidInput,
                "reject zero exit_axis_in_s when exit_radius_m > 0");

    // omitting exit_axis_in_s must fail closed when exit_radius_m > 0 (no silent +x assumption)
    phys::NozzleExitFluxSpec omitted_axis;
    omitted_axis.exit_pos_in_s_m = {1.0, 0.0, 0.0};
    omitted_axis.exit_radius_m = 0.5;
    omitted_axis.mass_outflow_kg_s = 0.5;
    expect_true(phys::compute_nozzle_exit_tensor(omitted_axis, {}).status ==
                    phys::ControlVolumeStatus::InvalidInput,
                "reject omitted default exit_axis_in_s when exit_radius_m > 0");

    // factory derives exhaust axis as -thrust_dir_in_s
    const auto from_thr = phys::NozzleExitFluxSpec::from_thruster_direction(
        {2.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, 0.8, 0.5);
    const auto nt_thr = phys::compute_nozzle_exit_tensor(from_thr, {0.0, 0.0, 0.0});
    expect_true(nt_thr.ok && nt_thr.model_kind == phys::NozzleModelKind::UniformCircularFiniteArea,
                "from_thruster_direction produces valid finite-area tensor");
    expect_rel_near(nt_thr.j_nozzle_m2(0, 0), 0.32, 1e-15, "from_thruster_direction j_xx");
    expect_rel_near(nt_thr.j_nozzle_m2(1, 1), 4.16, 1e-15, "from_thruster_direction j_yy");

    phys::ControlVolumeRotationalInput nan_w;
    nan_w.i_cm_b = Mat3::diagonal(100.0, 100.0, 100.0);
    nan_w.omega_b.x = nan;
    expect_true(phys::evaluate_control_volume_omega_dot(nan_w).status ==
                    phys::ControlVolumeStatus::NumericalError,
                "reject non-finite omega_b");
}

} // namespace

int main() {
    test_point_exit_paired_mass_removal_and_limits();
    test_finite_area_circular_nozzle_tensor_and_damping();
    test_acceptance_invariants_and_wheel_gyro();
    test_independent_inertial_angular_momentum_residual();
    test_validation_guards();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_jet_damping\n";
    return EXIT_SUCCESS;
}
