#pragma once

#include "cad/assembly/spacecraft_assembly.hpp"
#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "physics/propulsion/propellant_flow.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace warpcad::physics {

// per-thruster throttle command paired with resolved assembly thruster index
struct ThrusterCommand {
    std::size_t thruster_index = 0;
    double throttle = 0.0;  // [0, 1]
};

struct BodyWrenchResult {
    math::Vec3 net_force_b_n{};    // expressed in f_s / f_cm
    math::Vec3 net_force_i_n{};    // transformed to f_i via q_bi
    math::Vec3 net_torque_b_n_m{}; // summed (r_t_s - r_cm_s) cross f_k_b in f_cm
};

// evaluate combined body wrench and inertial force from pre-resolved assembly thrusters
// constant-mass approximation helper (no propellant depletion in phase 2c)
inline BodyWrenchResult evaluate_body_thrusters(
    const std::vector<cad::ResolvedThruster>& resolved_thrusters,
    const std::vector<double>& max_thrusts_vac_n,
    const std::vector<double>& throttles,
    const math::Quat& q_bi) {
    const std::size_t n = resolved_thrusters.size();
    if (max_thrusts_vac_n.size() != n || throttles.size() != n) {
        throw std::invalid_argument("thruster array size mismatch");
    }
    if (!q_bi.is_unit(1e-9)) {
        throw std::domain_error("q_bi must be a unit quaternion");
    }

    BodyWrenchResult out;
    for (std::size_t k = 0; k < n; ++k) {
        const double f_max = max_thrusts_vac_n[k];
        const double thr = throttles[k];
        if (!std::isfinite(f_max) || f_max < 0.0) {
            throw std::domain_error("thruster max_thrust_vac_n must be finite and non-negative");
        }
        if (!std::isfinite(thr) || thr < 0.0 || thr > 1.0) {
            throw std::domain_error("thruster throttle must be finite and in [0, 1]");
        }
        const double f_mag = f_max * thr;
        if (f_mag == 0.0) {
            continue;
        }
        const auto& rt = resolved_thrusters[k];
        if (!rt.force_dir_in_s.is_unit(1e-9) || !rt.lever_arm_in_cm_m.is_finite()) {
            throw std::domain_error("invalid resolved thruster geometry");
        }
        const math::Vec3 f_b = rt.force_dir_in_s * f_mag;
        const math::Vec3 tau_b = rt.lever_arm_in_cm_m.cross(f_b);
        out.net_force_b_n += f_b;
        out.net_torque_b_n_m += tau_b;
        if (!out.net_force_b_n.is_finite() || !out.net_torque_b_n_m.is_finite()) {
            throw std::overflow_error("body wrench overflow");
        }
    }

    out.net_force_i_n = q_bi.rotate(out.net_force_b_n);
    if (!out.net_force_i_n.is_finite()) {
        throw std::overflow_error("inertial force overflow");
    }
    return out;
}

struct VariableMassWrenchResult {
    math::Vec3 net_force_b_n{};               // expressed in f_s / f_cm
    math::Vec3 net_force_i_n{};               // transformed to f_i via q_bi
    math::Vec3 net_torque_b_n_m{};            // summed (r_t_s - r_cm_s) cross f_k_b in f_cm
    std::vector<double> tank_mass_flows_kg_s{}; // positive depletion rate magnitude per tank
};

// evaluate variable-mass thruster wrench and per-tank depletion rates using authoritative
// max_thrust_vac_n, isp_vac_s, and linked_tank_index from resolved assembly thrusters
inline VariableMassWrenchResult evaluate_variable_mass_thrusters(
    const std::vector<cad::ResolvedThruster>& resolved_thrusters,
    const std::vector<double>& throttles,
    const std::vector<double>& tank_masses_kg,
    const math::Quat& q_bi) {
    const std::size_t n = resolved_thrusters.size();
    if (throttles.size() != n) {
        throw std::invalid_argument("thruster throttle array size mismatch");
    }
    if (!q_bi.is_unit(1e-9)) {
        throw std::domain_error("q_bi must be a unit quaternion");
    }

    VariableMassWrenchResult out;
    out.tank_mass_flows_kg_s.assign(tank_masses_kg.size(), 0.0);

    for (std::size_t k = 0; k < n; ++k) {
        const auto& rt = resolved_thrusters[k];
        const double thr = throttles[k];
        if (!std::isfinite(thr) || thr < 0.0 || thr > 1.0) {
            throw std::domain_error("thruster throttle must be finite and in [0, 1]");
        }
        if (!std::isfinite(rt.max_thrust_vac_n) || rt.max_thrust_vac_n < 0.0) {
            throw std::domain_error("resolved thruster max_thrust_vac_n invalid");
        }
        const double f_mag = rt.max_thrust_vac_n * thr;
        if (f_mag == 0.0) {
            continue;
        }
        if (!std::isfinite(rt.isp_vac_s) || rt.isp_vac_s <= 0.0) {
            throw std::domain_error("active thruster requires finite positive isp_vac_s");
        }
        if (rt.linked_tank_index == cad::ThrusterMount::kNoTank ||
            rt.linked_tank_index >= tank_masses_kg.size()) {
            throw std::domain_error("active thruster requires a valid linked propellant tank");
        }
        const double m_tank = tank_masses_kg[rt.linked_tank_index];
        if (!std::isfinite(m_tank) || m_tank < 0.0) {
            throw std::domain_error("tank mass must be finite and non-negative");
        }
        if (m_tank == 0.0) {
            // independent flameout: this tank is depleted, skip this engine only
            continue;
        }
        if (!rt.force_dir_in_s.is_unit(1e-9) || !rt.lever_arm_in_cm_m.is_finite()) {
            throw std::domain_error("invalid resolved thruster geometry");
        }

        const math::Vec3 f_b = rt.force_dir_in_s * f_mag;
        const math::Vec3 tau_b = rt.lever_arm_in_cm_m.cross(f_b);
        const double mdot = mass_flow_rate_kg_s(f_mag, rt.isp_vac_s);
        if (!std::isfinite(mdot) || mdot <= 0.0) {
            throw std::domain_error("invalid thruster mass flow rate");
        }

        out.net_force_b_n += f_b;
        out.net_torque_b_n_m += tau_b;
        out.tank_mass_flows_kg_s[rt.linked_tank_index] += mdot;
        if (!out.net_force_b_n.is_finite() || !out.net_torque_b_n_m.is_finite() ||
            !std::isfinite(out.tank_mass_flows_kg_s[rt.linked_tank_index])) {
            throw std::overflow_error("variable-mass body wrench or flow overflow");
        }
    }

    out.net_force_i_n = q_bi.rotate(out.net_force_b_n);
    if (!out.net_force_i_n.is_finite()) {
        throw std::overflow_error("inertial force overflow");
    }
    return out;
}

} // namespace warpcad::physics
