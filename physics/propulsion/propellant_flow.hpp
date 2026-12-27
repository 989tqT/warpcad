#pragma once

#include "core/units/si_units.hpp"
#include "physics/propulsion/engine.hpp"

#include <cmath>
#include <limits>

namespace warpcad::physics {

// effective exhaust velocity v_e = isp * g_0 (m/s)
constexpr double exhaust_velocity_m_s(double isp_vac_s) {
    return isp_vac_s * units::kStandardGravity;
}

// propellant mass flow rate m_dot = f / (isp * g_0) (kg/s), positive magnitude
inline double mass_flow_rate_kg_s(double thrust_n, double isp_vac_s) {
    if (thrust_n <= 0.0) {
        return 0.0;
    }
    return thrust_n / exhaust_velocity_m_s(isp_vac_s);
}

struct ThrustEval {
    math::Vec3 force_n{};
    double mass_flow_kg_s = 0.0;  // positive magnitude consumed
};

inline ThrustEval evaluate_engine_thrust(const EngineSpec& engine,
                                         bool burn_active,
                                         double propellant_mass_kg) {
    if (!burn_active || !engine.is_firing(propellant_mass_kg)) {
        return {};
    }
    const double thrust = engine.nominal_thrust_n();
    const double mdot = mass_flow_rate_kg_s(thrust, engine.isp_vac_s);
    return {engine.direction_i * thrust, mdot};
}

// remaining seconds until propellant depletion at constant flow rate
inline double remaining_burn_time_s(double propellant_mass_kg, double m_dot_kg_s) {
    if (propellant_mass_kg <= 0.0) {
        return 0.0;
    }
    if (m_dot_kg_s <= 0.0 || !std::isfinite(m_dot_kg_s)) {
        return std::numeric_limits<double>::infinity();
    }
    return propellant_mass_kg / m_dot_kg_s;
}

} // namespace warpcad::physics
