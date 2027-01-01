#pragma once

#include "core/math/vec3.hpp"

#include <algorithm>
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

} // namespace warpcad::physics
