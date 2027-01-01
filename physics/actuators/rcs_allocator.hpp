#pragma once

#include "core/math/vec3.hpp"
#include "core/units/si_units.hpp"
#include "physics/actuators/reaction_wheel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <set>
#include <string>
#include <vector>

namespace warpcad::physics {

struct RcsThrusterSpec {
    std::string id{};
    math::Vec3 position_in_s_m{};  // mount/exit position in f_s (m)
    math::Vec3 thrust_dir_in_s{};  // force direction on spacecraft in f_s (normalized on eval)
    double max_thrust_n = 0.0;     // maximum vacuum thrust (n, > 0)
    double isp_vac_s = 0.0;        // vacuum specific impulse (s, > 0)
    std::size_t linked_tank_index = 0;
};

struct RcsThrusterAllocation {
    std::string id{};
    double throttle = 0.0;           // clamped in [0, 1]
    math::Vec3 force_b_n{};          // realized force on spacecraft in f_cm (n)
    math::Vec3 torque_b_n_m{};       // realized lever-arm torque in f_cm (n*m)
    double mass_outflow_kg_s = 0.0;  // positive outflow m_dot_e (kg/s)
};

struct RcsAllocationResult {
    bool ok = false;
    ActuatorStatus status = ActuatorStatus::InvalidInput;
    std::vector<RcsThrusterAllocation> thrusters{};
    std::vector<double> tank_mass_outflow_kg_s{};
    math::Vec3 total_force_b_n{};
    math::Vec3 total_torque_b_n_m{};
    math::Vec3 residual_torque_b_n_m{}; // tau_cmd - total_torque
    bool saturated = false;
    std::string error{};
};

// deterministic axis-directional non-negative rcs torque allocator (v0.1 heuristic)
// exact for orthogonal/axis-aligned thruster groups; cross-coupled multi-axis thrusters
// report mismatch via residual_torque_b_n_m and saturated=true (no lp/pseudoinverse)
inline RcsAllocationResult allocate_rcs_torque(const std::vector<RcsThrusterSpec>& thrusters,
                                               const math::Vec3& com_in_s_m,
                                               const math::Vec3& tau_cmd_b_n_m,
                                               const std::vector<double>& tank_masses_kg) {
    RcsAllocationResult out;
    if (!com_in_s_m.is_finite() || !tau_cmd_b_n_m.is_finite()) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite com offset or commanded rcs torque";
        return out;
    }
    for (double m : tank_masses_kg) {
        if (!std::isfinite(m)) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "non-finite tank mass in rcs allocation";
            return out;
        }
        if (m < 0.0) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "negative tank mass in rcs allocation";
            return out;
        }
    }

    std::set<std::string, std::less<>> seen_ids;
    std::vector<math::Vec3> unit_force(thrusters.size());
    std::vector<math::Vec3> unit_torque(thrusters.size());
    std::vector<bool> available(thrusters.size(), false);

    for (std::size_t i = 0; i < thrusters.size(); ++i) {
        const auto& t = thrusters[i];
        if (t.id.empty()) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "rcs thruster id must not be empty";
            return out;
        }
        if (!seen_ids.insert(t.id).second) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "duplicate rcs thruster id: " + t.id;
            return out;
        }
        if (!t.position_in_s_m.is_finite() || !t.thrust_dir_in_s.is_finite() ||
            !std::isfinite(t.max_thrust_n) || !std::isfinite(t.isp_vac_s)) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "non-finite rcs thruster parameter for id: " + t.id;
            return out;
        }
        if (t.max_thrust_n <= 0.0 || t.isp_vac_s <= 0.0) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "rcs max_thrust_n and isp_vac_s must be positive for id: " + t.id;
            return out;
        }
        const double ve = t.isp_vac_s * units::kStandardGravity;
        if (!std::isfinite(ve) || ve <= 0.0) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "invalid effective exhaust velocity for id: " + t.id;
            return out;
        }
        if (t.linked_tank_index >= tank_masses_kg.size()) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "rcs linked_tank_index out of range for id: " + t.id;
            return out;
        }
        const double d_norm = t.thrust_dir_in_s.norm();
        if (!std::isfinite(d_norm) || d_norm <= 1e-12) {
            out.status = ActuatorStatus::InvalidInput;
            out.error = "rcs thrust_dir_in_s must be non-zero for id: " + t.id;
            return out;
        }
        const math::Vec3 f_max = (t.thrust_dir_in_s / d_norm) * t.max_thrust_n;
        const math::Vec3 lever = t.position_in_s_m - com_in_s_m;
        unit_force[i] = f_max;
        unit_torque[i] = lever.cross(f_max);
        if (!unit_force[i].is_finite() || !unit_torque[i].is_finite()) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "non-finite rcs force or torque vector for id: " + t.id;
            return out;
        }
        available[i] = (tank_masses_kg[t.linked_tank_index] > 0.0);
    }

    // per-axis torque-squared denominator for dimensionless directional sharing
    const std::array<double, 3> cmd{tau_cmd_b_n_m.x, tau_cmd_b_n_m.y, tau_cmd_b_n_m.z};
    std::array<double, 3> cap_sq{0.0, 0.0, 0.0};
    for (std::size_t a = 0; a < 3; ++a) {
        if (cmd[a] == 0.0) {
            continue;
        }
        for (std::size_t i = 0; i < thrusters.size(); ++i) {
            if (!available[i]) {
                continue;
            }
            const double ua = (a == 0) ? unit_torque[i].x : ((a == 1) ? unit_torque[i].y : unit_torque[i].z);
            const double prod = cmd[a] * ua;
            if (!std::isfinite(prod)) {
                out.status = ActuatorStatus::NumericalError;
                out.error = "non-finite rcs torque projection for id: " + thrusters[i].id;
                return out;
            }
            if (prod > 0.0) {
                const double ua_sq = ua * ua;
                cap_sq[a] += ua_sq;
                if (!std::isfinite(ua_sq) || !std::isfinite(cap_sq[a])) {
                    out.status = ActuatorStatus::NumericalError;
                    out.error = "rcs torque-squared capacity overflow";
                    return out;
                }
            }
        }
    }

    out.thrusters.resize(thrusters.size());
    out.tank_mass_outflow_kg_s.assign(tank_masses_kg.size(), 0.0);
    math::Vec3 f_tot{0.0, 0.0, 0.0};
    math::Vec3 t_tot{0.0, 0.0, 0.0};

    for (std::size_t i = 0; i < thrusters.size(); ++i) {
        double raw_u = 0.0;
        if (available[i]) {
            for (std::size_t a = 0; a < 3; ++a) {
                if (cap_sq[a] <= 0.0) {
                    continue;
                }
                const double ua = (a == 0) ? unit_torque[i].x : ((a == 1) ? unit_torque[i].y : unit_torque[i].z);
                const double prod = cmd[a] * ua;
                if (prod > 0.0) {
                    raw_u += prod / cap_sq[a];
                    if (!std::isfinite(raw_u)) {
                        out.status = ActuatorStatus::NumericalError;
                        out.error = "non-finite rcs throttle demand for id: " + thrusters[i].id;
                        return out;
                    }
                }
            }
        }
        const double u = std::clamp(raw_u, 0.0, 1.0);
        if (u != raw_u) {
            out.saturated = true;
        }
        const math::Vec3 fi = unit_force[i] * u;
        const math::Vec3 ti = unit_torque[i] * u;
        const double mdot_e = (u * thrusters[i].max_thrust_n) /
                              (thrusters[i].isp_vac_s * units::kStandardGravity);
        if (!fi.is_finite() || !ti.is_finite() || !std::isfinite(mdot_e)) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "non-finite rcs thruster output or mass outflow for id: " + thrusters[i].id;
            return out;
        }

        double& tank_mdot = out.tank_mass_outflow_kg_s[thrusters[i].linked_tank_index];
        tank_mdot += mdot_e;
        if (!std::isfinite(tank_mdot)) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "rcs tank mass outflow overflow";
            return out;
        }

        out.thrusters[i] = {thrusters[i].id, u, fi, ti, mdot_e};
        f_tot += fi;
        t_tot += ti;
        if (!f_tot.is_finite() || !t_tot.is_finite()) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "non-finite rcs force or torque accumulation";
            return out;
        }
    }

    const math::Vec3 residual = tau_cmd_b_n_m - t_tot;
    if (!residual.is_finite()) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite rcs residual torque";
        return out;
    }
    const double residual_norm = std::hypot(residual.x, residual.y, residual.z);
    const double cmd_norm = std::hypot(tau_cmd_b_n_m.x, tau_cmd_b_n_m.y, tau_cmd_b_n_m.z);
    if (!std::isfinite(residual_norm) || !std::isfinite(cmd_norm)) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "rcs residual or command torque magnitude overflow";
        return out;
    }
    if (residual_norm > 1e-12 * std::max(1.0, cmd_norm)) {
        // insufficient authority (missing axis thruster or empty tank) or cross-axis coupling
        out.saturated = true;
    }

    out.ok = true;
    out.status = ActuatorStatus::Ok;
    out.total_force_b_n = f_tot;
    out.total_torque_b_n_m = t_tot;
    out.residual_torque_b_n_m = residual;
    return out;
}

} // namespace warpcad::physics
