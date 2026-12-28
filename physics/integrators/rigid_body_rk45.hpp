#pragma once

#include "physics/dynamics/rigid_body_state.hpp"
#include "physics/integrators/rk4.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace warpcad::physics {

struct RigidBodyRk45Config {
    double rtol = 1e-10;
    double atol_pos_m = 1e-6;
    double atol_vel_m_s = 1e-9;
    double atol_quat = 1e-12;
    double atol_omega_rad_s = 1e-12;
    double atol_mass_kg = 1e-12;
    double h_initial_s = 0.5;
    double h_min_s = 1e-9;
    double h_max_s = 60.0;
    double quat_min_norm = 1e-12;
    bool enforce_non_negative_tanks = false;
    std::size_t max_rejected_per_step = 64;
    std::size_t max_total_steps = 1000000;

    bool is_valid() const {
        return std::isfinite(rtol) && rtol > 0.0 &&
               std::isfinite(atol_pos_m) && atol_pos_m > 0.0 &&
               std::isfinite(atol_vel_m_s) && atol_vel_m_s > 0.0 &&
               std::isfinite(atol_quat) && atol_quat > 0.0 &&
               std::isfinite(atol_omega_rad_s) && atol_omega_rad_s > 0.0 &&
               std::isfinite(atol_mass_kg) && atol_mass_kg > 0.0 &&
               std::isfinite(h_initial_s) && h_initial_s > 0.0 &&
               std::isfinite(h_min_s) && h_min_s > 0.0 &&
               std::isfinite(h_max_s) && h_max_s >= h_min_s &&
               std::isfinite(quat_min_norm) && quat_min_norm > 0.0 && quat_min_norm < 0.5 &&
               max_rejected_per_step > 0 && max_total_steps > 0;
    }

    constexpr double atol_for(std::size_t idx) const {
        if (idx < 3) return atol_pos_m;
        if (idx < 6) return atol_vel_m_s;
        if (idx < 10) return atol_quat;
        if (idx < 13) return atol_omega_rad_s;
        return atol_mass_kg;
    }
};

struct RigidBodyRk45Result {
    IntegratorStatus status = IntegratorStatus::Ok;
    AugmentedState state{};
    double t_s = 0.0;
    double next_h_s = 0.5;
    double max_quat_norm_drift = 0.0;
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
};

// dormand-prince 5(4) adaptive integrator for augmented 6-dof state (13 + n_tanks)
template <typename RhsFn>
RigidBodyRk45Result rigid_body_rk45_integrate(double t0_s,
                                              double t_end_s,
                                              const AugmentedState& y0,
                                              const RigidBodyRk45Config& cfg,
                                              RhsFn&& rhs,
                                              double h_hint_s = 0.0) {
    RigidBodyRk45Result out;
    out.state = y0;
    out.t_s = t0_s;

    if (!cfg.is_valid() || !std::isfinite(t0_s) || !std::isfinite(t_end_s) ||
        t_end_s < t0_s || !y0.is_finite() || !y0.has_non_negative_tanks() ||
        !y0.q_bi.is_unit(1e-9)) {
        out.status = IntegratorStatus::InvalidConfig;
        return out;
    }
    if (t_end_s == t0_s) {
        out.next_h_s = h_hint_s > 0.0 ? h_hint_s : cfg.h_initial_s;
        return out;
    }

    // dormand-prince 1980 butcher tableau
    constexpr double c2 = 1.0 / 5.0;
    constexpr double c3 = 3.0 / 10.0;
    constexpr double c4 = 4.0 / 5.0;
    constexpr double c5 = 8.0 / 9.0;

    constexpr double a21 = 1.0 / 5.0;
    constexpr double a31 = 3.0 / 40.0,        a32 = 9.0 / 40.0;
    constexpr double a41 = 44.0 / 45.0,       a42 = -56.0 / 15.0,      a43 = 32.0 / 9.0;
    constexpr double a51 = 19372.0 / 6561.0,  a52 = -25360.0 / 2187.0, a53 = 64448.0 / 6561.0, a54 = -212.0 / 729.0;
    constexpr double a61 = 9017.0 / 3168.0,   a62 = -355.0 / 33.0,     a63 = 46732.0 / 5247.0, a64 = 49.0 / 176.0, a65 = -5103.0 / 18656.0;

    constexpr double b1 = 35.0 / 384.0;
    constexpr double b3 = 500.0 / 1113.0;
    constexpr double b4 = 125.0 / 192.0;
    constexpr double b5 = -2187.0 / 6784.0;
    constexpr double b6 = 11.0 / 84.0;

    constexpr double e1 = 71.0 / 57600.0;
    constexpr double e3 = -71.0 / 16695.0;
    constexpr double e4 = 71.0 / 1920.0;
    constexpr double e5 = -17253.0 / 339200.0;
    constexpr double e6 = 22.0 / 525.0;
    constexpr double e7 = -1.0 / 40.0;

    double t = t0_s;
    AugmentedState y = y0;
    y.q_bi = y.q_bi.normalized();
    double h = (h_hint_s > 0.0 && std::isfinite(h_hint_s)) ? h_hint_s : cfg.h_initial_s;
    h = std::clamp(h, cfg.h_min_s, cfg.h_max_s);

    AugmentedState k1 = AugmentedState::zero_like(y0);
    AugmentedState k2 = AugmentedState::zero_like(y0);
    AugmentedState k3 = AugmentedState::zero_like(y0);
    AugmentedState k4 = AugmentedState::zero_like(y0);
    AugmentedState k5 = AugmentedState::zero_like(y0);
    AugmentedState k6 = AugmentedState::zero_like(y0);
    AugmentedState k7 = AugmentedState::zero_like(y0);

    if (!rhs(t, y, k1) || !k1.is_finite() || k1.tank_count() != y.tank_count()) {
        out.status = IntegratorStatus::RhsError;
        return out;
    }

    std::size_t consecutive_rejects = 0;
    bool prev_rejected = false;
    const std::size_t dim = y.dimension();

    auto handle_rhs_fail = [&](double step) -> bool {
        h = 0.5 * step;
        prev_rejected = true;
        ++out.rejected_steps;
        if (++consecutive_rejects > cfg.max_rejected_per_step || h < cfg.h_min_s) {
            out.status = IntegratorStatus::RhsError;
            out.state = y;
            out.t_s = t;
            return true;
        }
        return false;
    };

    while (t < t_end_s) {
        if (out.accepted_steps >= cfg.max_total_steps) {
            out.status = IntegratorStatus::MaxStepsExceeded;
            out.state = y;
            out.t_s = t;
            out.next_h_s = h;
            return out;
        }

        const double remaining = t_end_s - t;
        const bool is_final = h >= remaining;
        const double step = is_final ? remaining : h;

        auto stage_ok = [&](const AugmentedState& s) -> bool {
            return s.is_finite() && (!cfg.enforce_non_negative_tanks || s.has_non_negative_tanks());
        };

        const AugmentedState s2 = y + step * (a21 * k1);
        if (!stage_ok(s2) || !rhs(t + c2 * step, s2, k2) || !k2.is_finite()) {
            if (handle_rhs_fail(step)) return out;
            continue;
        }

        const AugmentedState s3 = y + step * (a31 * k1 + a32 * k2);
        if (!stage_ok(s3) || !rhs(t + c3 * step, s3, k3) || !k3.is_finite()) {
            if (handle_rhs_fail(step)) return out;
            continue;
        }

        const AugmentedState s4 = y + step * (a41 * k1 + a42 * k2 + a43 * k3);
        if (!stage_ok(s4) || !rhs(t + c4 * step, s4, k4) || !k4.is_finite()) {
            if (handle_rhs_fail(step)) return out;
            continue;
        }

        const AugmentedState s5 = y + step * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4);
        if (!stage_ok(s5) || !rhs(t + c5 * step, s5, k5) || !k5.is_finite()) {
            if (handle_rhs_fail(step)) return out;
            continue;
        }

        const AugmentedState s6 = y + step * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5);
        if (!stage_ok(s6) || !rhs(t + step, s6, k6) || !k6.is_finite()) {
            if (handle_rhs_fail(step)) return out;
            continue;
        }

        AugmentedState y_next = y + step * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6);
        if (!stage_ok(y_next) || !rhs(t + step, y_next, k7) || !k7.is_finite()) {
            if (handle_rhs_fail(step)) return out;
            continue;
        }

        const AugmentedState err = step * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * k7);
        double err_sq_sum = 0.0;
        for (std::size_t j = 0; j < dim; ++j) {
            const double scale = cfg.atol_for(j) + cfg.rtol * std::max(std::abs(y.at(j)), std::abs(y_next.at(j)));
            const double ratio = err.at(j) / scale;
            err_sq_sum += ratio * ratio;
        }
        const double err_norm = std::sqrt(err_sq_sum / static_cast<double>(dim));
        if (!std::isfinite(err_norm)) {
            out.status = IntegratorStatus::RhsError;
            out.state = y;
            out.t_s = t;
            return out;
        }

        if (err_norm <= 1.0) {
            const double q_norm = y_next.q_bi.norm();
            if (!std::isfinite(q_norm) || q_norm < cfg.quat_min_norm) {
                out.status = IntegratorStatus::RhsError;
                out.state = y;
                out.t_s = t;
                return out;
            }
            const double drift = std::abs(q_norm - 1.0);
            if (drift > out.max_quat_norm_drift) {
                out.max_quat_norm_drift = drift;
            }
            y_next.q_bi = {y_next.q_bi.w / q_norm, y_next.q_bi.x / q_norm,
                           y_next.q_bi.y / q_norm, y_next.q_bi.z / q_norm};

            t = is_final ? t_end_s : (t + step);
            y = std::move(y_next);
            ++out.accepted_steps;
            consecutive_rejects = 0;

            if (!is_final) {
                // recompute k1 at normalized accepted state to keep fsal consistent
                if (!rhs(t, y, k1) || !k1.is_finite()) {
                    out.status = IntegratorStatus::RhsError;
                    out.state = y;
                    out.t_s = t;
                    return out;
                }
                const double fac_raw = (err_norm == 0.0) ? 5.0 : (0.9 * std::pow(err_norm, -0.2));
                const double max_fac = prev_rejected ? 1.0 : 5.0;
                const double fac = std::clamp(fac_raw, 0.2, max_fac);
                h = std::clamp(step * fac, cfg.h_min_s, cfg.h_max_s);
            }
            prev_rejected = false;
        } else {
            const double fac = std::clamp(0.9 * std::pow(err_norm, -0.2), 0.1, 0.8);
            const double new_h = step * fac;
            prev_rejected = true;
            ++out.rejected_steps;
            if (++consecutive_rejects > cfg.max_rejected_per_step || new_h < cfg.h_min_s) {
                out.status = IntegratorStatus::StepSizeUnderflow;
                out.state = y;
                out.t_s = t;
                out.next_h_s = new_h;
                return out;
            }
            h = new_h;
        }
    }

    out.status = IntegratorStatus::Ok;
    out.state = std::move(y);
    out.t_s = t;
    out.next_h_s = h;
    return out;
}

// constant-inertia torque-free rigid-body propagation (phase 2b baseline)
// tanks stay constant; no thrust, no gravity, no variable inertia
inline RigidBodyRk45Result integrate_torque_free_rigid_body(double t0_s,
                                                            double t_end_s,
                                                            const AugmentedState& y0,
                                                            const math::Mat3& i_cm,
                                                            const RigidBodyRk45Config& cfg = {}) {
    math::Mat3 i_inv = math::Mat3::zero();
    if (!validate_rigid_inertia(i_cm, i_inv)) {
        RigidBodyRk45Result bad;
        bad.status = IntegratorStatus::InvalidConfig;
        bad.state = y0;
        bad.t_s = t0_s;
        return bad;
    }

    auto rhs = [&](double /*t*/, const AugmentedState& y, AugmentedState& dy) -> bool {
        if (!y.is_finite() || y.q_bi.norm() < cfg.quat_min_norm) {
            return false;
        }
        dy = AugmentedState::zero_like(y);
        dy.r_cm_i = y.v_cm_i;
        dy.v_cm_i = {};
        dy.q_bi = y.q_bi.derivative_from_body_omega(y.omega_b);
        dy.omega_b = rigid_body_omega_dot(i_cm, i_inv, y.omega_b);
        // tank_masses_kg derivatives remain identically 0.0 in phase 2b
        return dy.is_finite();
    };

    return rigid_body_rk45_integrate(t0_s, t_end_s, y0, cfg, rhs);
}

} // namespace warpcad::physics
