#pragma once

#include "core/math/mat3.hpp"
#include "core/math/vec3.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <set>
#include <string>
#include <vector>

namespace warpcad::physics {

enum class ActuatorStatus {
    Ok,
    InvalidInput,
    NumericalError,
};

// reaction wheel specification with separated motor torque and rotor momentum interval limits
struct ReactionWheelSpec {
    std::string id{};
    math::Vec3 spin_axis_b{};      // body-fixed rotor spin axis in f_cm (normalized on eval)
    double max_torque_n_m = 0.0;   // symmetric motor torque bound [-max_torque, +max_torque]
    double h_min_n_m_s = 0.0;      // lower rotor angular-momentum bound (n*m*s)
    double h_max_n_m_s = 0.0;      // upper rotor angular-momentum bound (n*m*s)

    static ReactionWheelSpec symmetric(std::string wheel_id,
                                       const math::Vec3& axis_b,
                                       double max_torque,
                                       double h_abs_max) {
        return {std::move(wheel_id), axis_b, max_torque, -h_abs_max, h_abs_max};
    }

    ActuatorStatus validate(math::Vec3& axis_unit_out, std::string& error_out) const {
        if (id.empty()) {
            error_out = "reaction wheel id must not be empty";
            return ActuatorStatus::InvalidInput;
        }
        if (!spin_axis_b.is_finite() || !std::isfinite(max_torque_n_m) ||
            !std::isfinite(h_min_n_m_s) || !std::isfinite(h_max_n_m_s)) {
            error_out = "non-finite reaction wheel parameter for id: " + id;
            return ActuatorStatus::NumericalError;
        }
        const double axis_norm = spin_axis_b.norm();
        if (!std::isfinite(axis_norm) || axis_norm <= 1e-12) {
            error_out = "reaction wheel spin_axis_b must be non-zero for id: " + id;
            return ActuatorStatus::InvalidInput;
        }
        if (max_torque_n_m <= 0.0) {
            error_out = "reaction wheel max_torque_n_m must be positive for id: " + id;
            return ActuatorStatus::InvalidInput;
        }
        if (h_min_n_m_s > h_max_n_m_s) {
            error_out = "reaction wheel h_min_n_m_s must be <= h_max_n_m_s for id: " + id;
            return ActuatorStatus::InvalidInput;
        }
        axis_unit_out = spin_axis_b / axis_norm;
        return ActuatorStatus::Ok;
    }
};

struct ReactionWheelEvalResult {
    bool ok = false;
    ActuatorStatus status = ActuatorStatus::InvalidInput;
    math::Vec3 axis_unit_b{};
    double tau_eff_on_sc_n_m = 0.0;   // effective wheel torque applied onto spacecraft
    double h_dot_n_m_s_per_s = 0.0;   // rotor momentum rate (-tau_eff_on_sc)
    bool torque_saturated = false;
    bool momentum_saturated = false;
    std::string error{};
};

struct ReactionWheelAggregateResult {
    bool ok = false;
    ActuatorStatus status = ActuatorStatus::InvalidInput;
    math::Vec3 h_w_total_b_n_m_s{};   // sum_w h_w * a_w,b
    math::Vec3 tau_rw_on_sc_b_n_m{};  // sum_w tau_eff_w * a_w,b
    std::vector<double> h_dot_n_m_s_per_s{};
    bool any_torque_saturated = false;
    bool any_momentum_saturated = false;
    std::string error{};
};

struct ReactionWheelAllocationResult {
    bool ok = false;
    ActuatorStatus status = ActuatorStatus::InvalidInput;
    std::vector<double> wheel_torque_cmds_n_m{}; // allocated per-wheel motor torques onto sc
    math::Vec3 h_w_total_b_n_m_s{};              // sum_w h_w * a_w,b
    math::Vec3 tau_rw_on_sc_b_n_m{};             // achieved sum_w tau_eff_w * a_w,b
    math::Vec3 residual_torque_b_n_m{};          // tau_cmd_b_n_m - tau_rw_on_sc_b_n_m
    std::vector<double> h_dot_n_m_s_per_s{};
    bool any_torque_saturated = false;
    bool any_momentum_saturated = false;
    bool allocation_saturated = false;           // true when residual exceeds tolerance
    std::string error{};
};

// evaluate single wheel: tau_cmd_on_sc_n_m is commanded motor torque applied onto spacecraft
// reaction torque on rotor is h_dot = -tau_eff_on_sc
inline ReactionWheelEvalResult evaluate_reaction_wheel(const ReactionWheelSpec& spec,
                                                       double h_w_n_m_s,
                                                       double tau_cmd_on_sc_n_m) {
    ReactionWheelEvalResult out;
    out.status = spec.validate(out.axis_unit_b, out.error);
    if (out.status != ActuatorStatus::Ok) {
        return out;
    }
    if (!std::isfinite(h_w_n_m_s) || !std::isfinite(tau_cmd_on_sc_n_m)) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite reaction wheel momentum or command torque for id: " + spec.id;
        return out;
    }
    if (h_w_n_m_s < spec.h_min_n_m_s || h_w_n_m_s > spec.h_max_n_m_s) {
        out.status = ActuatorStatus::InvalidInput;
        out.error = "reaction wheel momentum outside [h_min, h_max] for id: " + spec.id;
        return out;
    }

    // clamp motor torque first
    double tau_eff = std::clamp(tau_cmd_on_sc_n_m, -spec.max_torque_n_m, spec.max_torque_n_m);
    out.torque_saturated = (tau_eff != tau_cmd_on_sc_n_m);

    // enforce momentum/speed boundary without discarding excess momentum
    const double h_dot_candidate = -tau_eff;
    if ((h_w_n_m_s >= spec.h_max_n_m_s && h_dot_candidate > 0.0) ||
        (h_w_n_m_s <= spec.h_min_n_m_s && h_dot_candidate < 0.0)) {
        tau_eff = 0.0;
        out.momentum_saturated = true;
    }

    out.ok = true;
    out.status = ActuatorStatus::Ok;
    out.tau_eff_on_sc_n_m = tau_eff;
    out.h_dot_n_m_s_per_s = -tau_eff;
    return out;
}

inline bool wheels_within_bounds(const std::vector<ReactionWheelSpec>& specs,
                                 const std::vector<double>& wheel_momenta_n_m_s) {
    if (specs.size() != wheel_momenta_n_m_s.size()) {
        return false;
    }
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const double h = wheel_momenta_n_m_s[i];
        if (!std::isfinite(h) || h < specs[i].h_min_n_m_s || h > specs[i].h_max_n_m_s) {
            return false;
        }
    }
    return true;
}

inline ReactionWheelAggregateResult aggregate_reaction_wheels(
    const std::vector<ReactionWheelSpec>& specs,
    const std::vector<double>& wheel_momenta_n_m_s,
    const std::vector<double>& tau_cmds_on_sc_n_m) {
    ReactionWheelAggregateResult out;
    if (specs.size() != wheel_momenta_n_m_s.size() ||
        specs.size() != tau_cmds_on_sc_n_m.size()) {
        out.status = ActuatorStatus::InvalidInput;
        out.error = "reaction wheel vector size mismatch";
        return out;
    }

    std::set<std::string, std::less<>> seen_ids;
    out.h_dot_n_m_s_per_s.resize(specs.size(), 0.0);

    for (std::size_t i = 0; i < specs.size(); ++i) {
        if (!seen_ids.insert(specs[i].id).second) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "duplicate reaction wheel id: " + specs[i].id;
            return out;
        }
        const auto ev = evaluate_reaction_wheel(specs[i], wheel_momenta_n_m_s[i],
                                                tau_cmds_on_sc_n_m[i]);
        if (!ev.ok) {
            out.status = ev.status;
            out.error = ev.error;
            return out;
        }
        out.h_w_total_b_n_m_s += ev.axis_unit_b * wheel_momenta_n_m_s[i];
        out.tau_rw_on_sc_b_n_m += ev.axis_unit_b * ev.tau_eff_on_sc_n_m;
        out.h_dot_n_m_s_per_s[i] = ev.h_dot_n_m_s_per_s;
        out.any_torque_saturated = out.any_torque_saturated || ev.torque_saturated;
        out.any_momentum_saturated = out.any_momentum_saturated || ev.momentum_saturated;
    }

    if (!out.h_w_total_b_n_m_s.is_finite() || !out.tau_rw_on_sc_b_n_m.is_finite()) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite aggregated reaction wheel vector";
        return out;
    }

    out.ok = true;
    out.status = ActuatorStatus::Ok;
    return out;
}

namespace detail {

// scale-normalized jacobi pseudoinverse solve for symmetric psd 3x3 gram matrix g
inline bool solve_symmetric_psd_pinv(const math::Mat3& g,
                                     const math::Vec3& rhs,
                                     math::Vec3& out_v,
                                     std::string& error_out) {
    if (!g.is_finite() || !rhs.is_finite()) {
        error_out = "non-finite input to reaction wheel pseudoinverse solve";
        return false;
    }
    const double scale = g.max_abs_entry();
    if (scale == 0.0) {
        out_v = {};
        return true;
    }

    math::Mat3 a;
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            a(r, c) = g(r, c) / scale;
        }
    }
    a(1, 0) = a(0, 1) = 0.5 * (a(0, 1) + a(1, 0));
    a(2, 0) = a(0, 2) = 0.5 * (a(0, 2) + a(2, 0));
    a(2, 1) = a(1, 2) = 0.5 * (a(1, 2) + a(2, 1));

    math::Mat3 q = math::Mat3::identity();
    bool converged = false;
    constexpr int kMaxIter = 64;
    for (int iter = 0; iter < kMaxIter; ++iter) {
        std::size_t p = 0;
        std::size_t qq = 1;
        double max_off = std::abs(a(0, 1));
        if (std::abs(a(0, 2)) > max_off) {
            p = 0;
            qq = 2;
            max_off = std::abs(a(0, 2));
        }
        if (std::abs(a(1, 2)) > max_off) {
            p = 1;
            qq = 2;
            max_off = std::abs(a(1, 2));
        }
        if (max_off <= 1e-15) {
            converged = true;
            break;
        }

        const double app = a(p, p);
        const double aqq = a(qq, qq);
        const double apq = a(p, qq);
        const double phi = 0.5 * std::atan2(2.0 * apq, aqq - app);
        const double c = std::cos(phi);
        const double s = std::sin(phi);

        const std::size_t r = 3 - p - qq;
        const double arp = a(r, p);
        const double arq = a(r, qq);
        a(p, p) = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        a(qq, qq) = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        a(p, qq) = 0.0;
        a(qq, p) = 0.0;
        a(r, p) = a(p, r) = c * arp - s * arq;
        a(r, qq) = a(qq, r) = s * arp + c * arq;

        for (std::size_t row = 0; row < 3; ++row) {
            const double qrp = q(row, p);
            const double qrq = q(row, qq);
            q(row, p) = c * qrp - s * qrq;
            q(row, qq) = s * qrp + c * qrq;
        }
    }

    if (!converged) {
        error_out = "reaction wheel jacobi eigensolver failed to converge";
        return false;
    }

    const double scaled_trace = g.trace() / scale;
    const double eig_trace = a(0, 0) + a(1, 1) + a(2, 2);
    if (!std::isfinite(eig_trace) || std::abs(eig_trace - scaled_trace) > 1e-11) {
        error_out = "reaction wheel jacobi eigensolver failed trace check";
        return false;
    }

    const std::array<double, 3> eig_vals{a(0, 0) * scale, a(1, 1) * scale, a(2, 2) * scale};
    double lambda_max = 0.0;
    for (double lv : eig_vals) {
        if (!std::isfinite(lv)) {
            error_out = "non-finite eigenvalue in reaction wheel allocator";
            return false;
        }
        if (lv > lambda_max) {
            lambda_max = lv;
        }
    }
    if (lambda_max <= 0.0) {
        out_v = {};
        return true;
    }

    const double cutoff = 1e-12 * lambda_max;
    math::Vec3 v{};
    for (std::size_t i = 0; i < 3; ++i) {
        if (eig_vals[i] <= cutoff) {
            continue;
        }
        const math::Vec3 col{q(0, i), q(1, i), q(2, i)};
        const double proj = col.dot(rhs);
        const double coeff = proj / eig_vals[i];
        if (!std::isfinite(proj) || !std::isfinite(coeff)) {
            error_out = "non-finite projection in reaction wheel allocator";
            return false;
        }
        v += col * coeff;
    }
    if (!v.is_finite()) {
        error_out = "non-finite solution vector in reaction wheel allocator";
        return false;
    }
    out_v = v;
    return true;
}

} // namespace detail

// deterministic kkt-aware bounded-variable least-squares (bvls) rwa allocator
// primary objective: min_{ell_i <= tau_i <= hi_i} 0.5 * ||A * tau - tau_cmd||^2
// secondary objective: returns unconstrained minimum-norm solution when feasible in phase 1
inline ReactionWheelAllocationResult allocate_reaction_wheel_torque(
    const std::vector<ReactionWheelSpec>& specs,
    const std::vector<double>& wheel_momenta_n_m_s,
    const math::Vec3& tau_cmd_b_n_m) {
    ReactionWheelAllocationResult out;
    if (specs.size() != wheel_momenta_n_m_s.size()) {
        out.status = ActuatorStatus::InvalidInput;
        out.error = "reaction wheel vector size mismatch";
        return out;
    }
    if (!tau_cmd_b_n_m.is_finite()) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite reaction wheel commanded body torque";
        return out;
    }
    const double cmd_norm = std::hypot(tau_cmd_b_n_m.x, tau_cmd_b_n_m.y, tau_cmd_b_n_m.z);
    if (!std::isfinite(cmd_norm)) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite reaction wheel command torque magnitude";
        return out;
    }

    const std::size_t n = specs.size();
    std::set<std::string, std::less<>> seen_ids;
    std::vector<math::Vec3> axes(n);
    std::vector<double> ell(n, 0.0);
    std::vector<double> hi(n, 0.0);
    std::vector<bool> at_high(n, false);
    std::vector<bool> at_low(n, false);
    double max_bound = 0.0;

    for (std::size_t i = 0; i < n; ++i) {
        if (!seen_ids.insert(specs[i].id).second) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "duplicate reaction wheel id: " + specs[i].id;
            return out;
        }
        out.status = specs[i].validate(axes[i], out.error);
        if (out.status != ActuatorStatus::Ok) {
            return out;
        }
        const double hw = wheel_momenta_n_m_s[i];
        if (!std::isfinite(hw)) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "non-finite reaction wheel momentum for id: " + specs[i].id;
            return out;
        }
        if (hw < specs[i].h_min_n_m_s || hw > specs[i].h_max_n_m_s) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "reaction wheel momentum outside [h_min, h_max] for id: " + specs[i].id;
            return out;
        }
        at_high[i] = (hw >= specs[i].h_max_n_m_s);
        at_low[i] = (hw <= specs[i].h_min_n_m_s);
        // h_dot = -tau_eff so upper momentum limit forbids negative tau_eff and lower forbids positive
        ell[i] = at_high[i] ? 0.0 : -specs[i].max_torque_n_m;
        hi[i] = at_low[i] ? 0.0 : specs[i].max_torque_n_m;
        max_bound = std::max({max_bound, std::abs(ell[i]), std::abs(hi[i])});
    }

    std::vector<double> tau(n, 0.0);
    bool bound_torque_sat = false;
    bool bound_mom_sat = false;

    if (cmd_norm > 0.0 && n > 0) {
        const double scale = std::max(cmd_norm, max_bound);
        if (!std::isfinite(scale) || scale <= 0.0) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "invalid scale in reaction wheel allocator";
            return out;
        }

        const math::Vec3 bs = tau_cmd_b_n_m / scale;
        const double bs_norm = std::hypot(bs.x, bs.y, bs.z);
        std::vector<double> ls(n, 0.0);
        std::vector<double> us(n, 0.0);
        // state: -1 at lower bound, 0 free, +1 at upper bound, 2 permanently locked (ell >= hi)
        std::vector<int> state(n, 0);
        math::Mat3 g0 = math::Mat3::zero();
        std::size_t unlocked_count = 0;

        for (std::size_t i = 0; i < n; ++i) {
            ls[i] = ell[i] / scale;
            us[i] = hi[i] / scale;
            if (ls[i] >= us[i]) {
                state[i] = 2;
                if (axes[i].dot(bs) != 0.0) {
                    bound_mom_sat = true;
                }
            } else {
                g0 = g0 + math::Mat3::outer(axes[i], axes[i]);
                ++unlocked_count;
            }
        }

        if (unlocked_count > 0) {
            // phase 1: unconstrained minimum-norm solution across unlocked wheels
            math::Vec3 v0{};
            if (!detail::solve_symmetric_psd_pinv(g0, bs, v0, out.error)) {
                out.status = ActuatorStatus::NumericalError;
                return out;
            }

            std::vector<double> t_s(n, 0.0);
            bool all_feasible = true;
            for (std::size_t i = 0; i < n; ++i) {
                if (state[i] == 2) {
                    continue;
                }
                const double t_i = axes[i].dot(v0);
                if (!std::isfinite(t_i)) {
                    out.status = ActuatorStatus::NumericalError;
                    out.error = "non-finite phase-1 wheel torque in reaction wheel allocator";
                    return out;
                }
                if (t_i < ls[i]) {
                    t_s[i] = ls[i];
                    state[i] = -1;
                    all_feasible = false;
                    if (at_high[i]) {
                        bound_mom_sat = true;
                    } else {
                        bound_torque_sat = true;
                    }
                } else if (t_i > us[i]) {
                    t_s[i] = us[i];
                    state[i] = 1;
                    all_feasible = false;
                    if (at_low[i]) {
                        bound_mom_sat = true;
                    } else {
                        bound_torque_sat = true;
                    }
                } else {
                    t_s[i] = t_i;
                    state[i] = 0;
                }
            }

            // phase 2: warm-started minimum-norm-step kkt-aware bvls active-set solver
            if (!all_feasible) {
                const double kkt_tol = 1e-12 * std::max(1.0, bs_norm);
                const std::size_t max_outer = 10 * n + 20;
                const std::size_t max_inner = 10 * n + 20;
                bool kkt_converged = false;

                for (std::size_t outer = 0; outer < max_outer; ++outer) {
                    for (std::size_t inner = 0; inner < max_inner; ++inner) {
                        math::Mat3 g = math::Mat3::zero();
                        math::Vec3 achieved{};
                        std::size_t free_count = 0;
                        for (std::size_t i = 0; i < n; ++i) {
                            achieved += axes[i] * t_s[i];
                            if (state[i] == 0) {
                                g = g + math::Mat3::outer(axes[i], axes[i]);
                                ++free_count;
                            }
                        }
                        if (free_count == 0) {
                            break;
                        }
                        const math::Vec3 cur_res = bs - achieved;
                        if (!cur_res.is_finite() || !g.is_finite()) {
                            out.status = ActuatorStatus::NumericalError;
                            out.error = "non-finite residual or gram matrix in bvls solver";
                            return out;
                        }

                        // minimum-norm step d_f prevents nullspace jumps when |free| > rank(a_f)
                        math::Vec3 v{};
                        if (!detail::solve_symmetric_psd_pinv(g, cur_res, v, out.error)) {
                            out.status = ActuatorStatus::NumericalError;
                            return out;
                        }

                        std::vector<double> df(n, 0.0);
                        double max_df = 0.0;
                        for (std::size_t i = 0; i < n; ++i) {
                            if (state[i] != 0) {
                                continue;
                            }
                            const double d_i = axes[i].dot(v);
                            if (!std::isfinite(d_i)) {
                                out.status = ActuatorStatus::NumericalError;
                                out.error = "non-finite step in bvls solver";
                                return out;
                            }
                            df[i] = d_i;
                            max_df = std::max(max_df, std::abs(d_i));
                        }
                        if (max_df <= 1e-15 * std::max(1.0, bs_norm)) {
                            break;
                        }

                        double alpha = 1.0;
                        for (std::size_t i = 0; i < n; ++i) {
                            if (state[i] != 0) {
                                continue;
                            }
                            const double d_i = df[i];
                            if (d_i < 0.0 && t_s[i] + d_i < ls[i]) {
                                alpha = std::min(alpha, (ls[i] - t_s[i]) / d_i);
                            } else if (d_i > 0.0 && t_s[i] + d_i > us[i]) {
                                alpha = std::min(alpha, (us[i] - t_s[i]) / d_i);
                            }
                        }
                        alpha = std::clamp(alpha, 0.0, 1.0);

                        if (alpha == 1.0) {
                            for (std::size_t i = 0; i < n; ++i) {
                                if (state[i] != 0) {
                                    continue;
                                }
                                const double next_v = t_s[i] + df[i];
                                if (next_v <= ls[i]) {
                                    t_s[i] = ls[i];
                                    state[i] = -1;
                                } else if (next_v >= us[i]) {
                                    t_s[i] = us[i];
                                    state[i] = 1;
                                } else {
                                    t_s[i] = next_v;
                                }
                            }
                            break;
                        }

                        for (std::size_t i = 0; i < n; ++i) {
                            if (state[i] != 0) {
                                continue;
                            }
                            const double d_i = df[i];
                            t_s[i] += alpha * d_i;
                            if (d_i < 0.0 && t_s[i] <= ls[i] + 1e-15) {
                                t_s[i] = ls[i];
                                state[i] = -1;
                            } else if (d_i > 0.0 && t_s[i] >= us[i] - 1e-15) {
                                t_s[i] = us[i];
                                state[i] = 1;
                            }
                        }
                    }

                    // outer kkt check: g = a^t * (a * tau - b)
                    math::Vec3 achieved{};
                    for (std::size_t i = 0; i < n; ++i) {
                        achieved += axes[i] * t_s[i];
                    }
                    const math::Vec3 grad_r = achieved - bs;
                    std::size_t release_idx = n;
                    double best_viol = kkt_tol;
                    for (std::size_t i = 0; i < n; ++i) {
                        if (state[i] == 2 || state[i] == 0) {
                            continue;
                        }
                        const double g_i = axes[i].dot(grad_r);
                        if (!std::isfinite(g_i)) {
                            out.status = ActuatorStatus::NumericalError;
                            out.error = "non-finite gradient in bvls kkt check";
                            return out;
                        }
                        if (state[i] == -1 && g_i < -best_viol) {
                            best_viol = -g_i;
                            release_idx = i;
                        } else if (state[i] == 1 && g_i > best_viol) {
                            best_viol = g_i;
                            release_idx = i;
                        }
                    }
                    if (release_idx == n) {
                        kkt_converged = true;
                        break;
                    }
                    // release bound variable with largest kkt violation (lowest-index tie break)
                    state[release_idx] = 0;
                }

                if (!kkt_converged) {
                    out.status = ActuatorStatus::NumericalError;
                    out.error = "reaction wheel bvls solver failed to reach kkt optimality";
                    return out;
                }

                // record active motor and momentum bounds hit during phase-2 redistribution
                for (std::size_t i = 0; i < n; ++i) {
                    if (state[i] == -1) {
                        if (at_high[i]) {
                            bound_mom_sat = true;
                        } else {
                            bound_torque_sat = true;
                        }
                    } else if (state[i] == 1) {
                        if (at_low[i]) {
                            bound_mom_sat = true;
                        } else {
                            bound_torque_sat = true;
                        }
                    }
                }
            }

            // unscale and clamp tightly onto [ell, hi] to prevent roundoff overshoot
            for (std::size_t i = 0; i < n; ++i) {
                const double val = std::clamp(t_s[i] * scale, ell[i], hi[i]);
                if (!std::isfinite(val)) {
                    out.status = ActuatorStatus::NumericalError;
                    out.error = "non-finite unscaled wheel torque in reaction wheel allocator";
                    return out;
                }
                tau[i] = val;
            }
        }
    }

    const auto agg = aggregate_reaction_wheels(specs, wheel_momenta_n_m_s, tau);
    if (!agg.ok) {
        out.status = agg.status;
        out.error = agg.error;
        return out;
    }

    const math::Vec3 residual = tau_cmd_b_n_m - agg.tau_rw_on_sc_b_n_m;
    if (!residual.is_finite()) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite reaction wheel residual torque";
        return out;
    }
    const double residual_norm = std::hypot(residual.x, residual.y, residual.z);
    if (!std::isfinite(residual_norm)) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite reaction wheel residual torque magnitude";
        return out;
    }

    out.ok = true;
    out.status = ActuatorStatus::Ok;
    out.wheel_torque_cmds_n_m = std::move(tau);
    out.h_w_total_b_n_m_s = agg.h_w_total_b_n_m_s;
    out.tau_rw_on_sc_b_n_m = agg.tau_rw_on_sc_b_n_m;
    out.residual_torque_b_n_m = residual;
    out.h_dot_n_m_s_per_s = agg.h_dot_n_m_s_per_s;
    out.any_torque_saturated = agg.any_torque_saturated || bound_torque_sat;
    out.any_momentum_saturated = agg.any_momentum_saturated || bound_mom_sat;
    out.allocation_saturated = (residual_norm > 1e-12 * std::max(1.0, cmd_norm));
    return out;
}

} // namespace warpcad::physics
