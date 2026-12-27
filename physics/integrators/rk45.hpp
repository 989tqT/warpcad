#pragma once

#include "physics/dynamics/translational_state.hpp"
#include "physics/integrators/rk4.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace warpcad::physics {

struct Rk45Config {
    double rtol = 1e-10;
    double atol_pos_m = 1e-6;
    double atol_vel_m_s = 1e-9;
    double atol_mass_kg = 1e-12;
    double h_initial_s = 1.0;
    double h_min_s = 1e-9;
    double h_max_s = 600.0;
    std::size_t max_rejected_per_step = 64;
    std::size_t max_total_steps = 1000000;

    bool is_valid() const {
        return std::isfinite(rtol) && rtol > 0.0 &&
               std::isfinite(atol_pos_m) && atol_pos_m > 0.0 &&
               std::isfinite(atol_vel_m_s) && atol_vel_m_s > 0.0 &&
               std::isfinite(atol_mass_kg) && atol_mass_kg > 0.0 &&
               std::isfinite(h_initial_s) && h_initial_s > 0.0 &&
               std::isfinite(h_min_s) && h_min_s > 0.0 &&
               std::isfinite(h_max_s) && h_max_s >= h_min_s &&
               max_rejected_per_step > 0 && max_total_steps > 0;
    }

    constexpr double atol_for(std::size_t idx) const {
        if (idx < 3) return atol_pos_m;
        if (idx < 6) return atol_vel_m_s;
        return atol_mass_kg;
    }
};

struct Rk45IntegrateResult {
    IntegratorStatus status = IntegratorStatus::Ok;
    State7 state{};
    double t_s = 0.0;
    double next_h_s = 1.0;
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
};

// dormand-prince 5(4) adaptive embedded runge-kutta integration over [t0, t_end]
template <typename RhsFn>
Rk45IntegrateResult rk45_integrate(double t0_s,
                                   double t_end_s,
                                   const State7& y0,
                                   const Rk45Config& cfg,
                                   RhsFn&& rhs,
                                   double h_hint_s = 0.0) {
    Rk45IntegrateResult out;
    out.state = y0;
    out.t_s = t0_s;

    if (!cfg.is_valid() || !std::isfinite(t0_s) || !std::isfinite(t_end_s) ||
        t_end_s < t0_s || !y0.is_finite()) {
        out.status = IntegratorStatus::InvalidConfig;
        return out;
    }
    if (t_end_s == t0_s) {
        out.next_h_s = h_hint_s > 0.0 ? h_hint_s : cfg.h_initial_s;
        return out;
    }

    // dormand-prince 1980 butcher tableau coefficients
    constexpr double c2 = 1.0 / 5.0;
    constexpr double c3 = 3.0 / 10.0;
    constexpr double c4 = 4.0 / 5.0;
    constexpr double c5 = 8.0 / 9.0;

    constexpr double a21 = 1.0 / 5.0;
    constexpr double a31 = 3.0 / 40.0,        a32 = 9.0 / 40.0;
    constexpr double a41 = 44.0 / 45.0,       a42 = -56.0 / 15.0,     a43 = 32.0 / 9.0;
    constexpr double a51 = 19372.0 / 6561.0,  a52 = -25360.0 / 2187.0, a53 = 64448.0 / 6561.0, a54 = -212.0 / 729.0;
    constexpr double a61 = 9017.0 / 3168.0,   a62 = -355.0 / 33.0,    a63 = 46732.0 / 5247.0, a64 = 49.0 / 176.0, a65 = -5103.0 / 18656.0;

    // b5 weights (same as a7x for fsal)
    constexpr double b1 = 35.0 / 384.0;
    constexpr double b3 = 500.0 / 1113.0;
    constexpr double b4 = 125.0 / 192.0;
    constexpr double b5 = -2187.0 / 6784.0;
    constexpr double b6 = 11.0 / 84.0;

    // error weights e = b5 - b4
    constexpr double e1 = 71.0 / 57600.0;
    constexpr double e3 = -71.0 / 16695.0;
    constexpr double e4 = 71.0 / 1920.0;
    constexpr double e5 = -17253.0 / 339200.0;
    constexpr double e6 = 22.0 / 525.0;
    constexpr double e7 = -1.0 / 40.0;

    double t = t0_s;
    State7 y = y0;
    double h = (h_hint_s > 0.0 && std::isfinite(h_hint_s)) ? h_hint_s : cfg.h_initial_s;
    h = std::clamp(h, cfg.h_min_s, cfg.h_max_s);

    State7 k1{}, k2{}, k3{}, k4{}, k5{}, k6{}, k7{};
    if (!rhs(t, y, k1) || !k1.is_finite()) {
        out.status = IntegratorStatus::RhsError;
        return out;
    }

    std::size_t consecutive_rejects = 0;
    bool prev_rejected = false;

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

        const State7 y2 = y + step * (a21 * k1);
        if (!y2.is_finite() || !rhs(t + c2 * step, y2, k2) || !k2.is_finite()) {
            // shrink step on rhs failure (e.g. trial step dipped below min radius)
            h = 0.5 * step;
            prev_rejected = true;
            ++out.rejected_steps;
            if (++consecutive_rejects > cfg.max_rejected_per_step || h < cfg.h_min_s) {
                out.status = IntegratorStatus::RhsError;
                out.state = y;
                out.t_s = t;
                return out;
            }
            continue;
        }

        const State7 s3 = y + step * (a31 * k1 + a32 * k2);
        if (!s3.is_finite() || !rhs(t + c3 * step, s3, k3) || !k3.is_finite()) {
            h = 0.5 * step;
            prev_rejected = true;
            ++out.rejected_steps;
            if (++consecutive_rejects > cfg.max_rejected_per_step || h < cfg.h_min_s) {
                out.status = IntegratorStatus::RhsError;
                out.state = y;
                out.t_s = t;
                return out;
            }
            continue;
        }

        const State7 s4 = y + step * (a41 * k1 + a42 * k2 + a43 * k3);
        if (!s4.is_finite() || !rhs(t + c4 * step, s4, k4) || !k4.is_finite()) {
            h = 0.5 * step;
            prev_rejected = true;
            ++out.rejected_steps;
            if (++consecutive_rejects > cfg.max_rejected_per_step || h < cfg.h_min_s) {
                out.status = IntegratorStatus::RhsError;
                out.state = y;
                out.t_s = t;
                return out;
            }
            continue;
        }

        const State7 s5 = y + step * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4);
        if (!s5.is_finite() || !rhs(t + c5 * step, s5, k5) || !k5.is_finite()) {
            h = 0.5 * step;
            prev_rejected = true;
            ++out.rejected_steps;
            if (++consecutive_rejects > cfg.max_rejected_per_step || h < cfg.h_min_s) {
                out.status = IntegratorStatus::RhsError;
                out.state = y;
                out.t_s = t;
                return out;
            }
            continue;
        }

        const State7 s6 = y + step * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5);
        if (!s6.is_finite() || !rhs(t + step, s6, k6) || !k6.is_finite()) {
            h = 0.5 * step;
            prev_rejected = true;
            ++out.rejected_steps;
            if (++consecutive_rejects > cfg.max_rejected_per_step || h < cfg.h_min_s) {
                out.status = IntegratorStatus::RhsError;
                out.state = y;
                out.t_s = t;
                return out;
            }
            continue;
        }

        const State7 y_next = y + step * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6);
        if (!y_next.is_finite() || !rhs(t + step, y_next, k7) || !k7.is_finite()) {
            h = 0.5 * step;
            prev_rejected = true;
            ++out.rejected_steps;
            if (++consecutive_rejects > cfg.max_rejected_per_step || h < cfg.h_min_s) {
                out.status = IntegratorStatus::RhsError;
                out.state = y;
                out.t_s = t;
                return out;
            }
            continue;
        }

        const State7 err = step * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * k7);
        double err_sq_sum = 0.0;
        for (std::size_t j = 0; j < State7::kDim; ++j) {
            const double scale = cfg.atol_for(j) + cfg.rtol * std::max(std::abs(y[j]), std::abs(y_next[j]));
            const double ratio = err[j] / scale;
            err_sq_sum += ratio * ratio;
        }
        const double err_norm = std::sqrt(err_sq_sum / static_cast<double>(State7::kDim));

        if (!std::isfinite(err_norm)) {
            out.status = IntegratorStatus::RhsError;
            out.state = y;
            out.t_s = t;
            return out;
        }

        if (err_norm <= 1.0) {
            t = is_final ? t_end_s : (t + step);
            y = y_next;
            k1 = k7; // fsal reuse
            ++out.accepted_steps;
            consecutive_rejects = 0;

            const double fac_raw = (err_norm == 0.0) ? 5.0 : (0.9 * std::pow(err_norm, -0.2));
            const double max_fac = prev_rejected ? 1.0 : 5.0;
            const double fac = std::clamp(fac_raw, 0.2, max_fac);
            if (!is_final) {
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
    out.state = y;
    out.t_s = t;
    out.next_h_s = h;
    return out;
}

} // namespace warpcad::physics
