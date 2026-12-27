#pragma once

#include "core/math/vec3.hpp"
#include "physics/gravity/point_mass_gravity.hpp"
#include "physics/integrators/rk45.hpp"
#include "physics/propulsion/engine.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace warpcad::simulation {

enum class IntegratorKind {
    Rk4,
    Rk45,
};

struct BurnWindow {
    double start_s = 0.0;
    double end_s = 0.0;

    void validate() const {
        if (!std::isfinite(start_s) || !std::isfinite(end_s) || end_s <= start_s) {
            throw std::domain_error("burn window must satisfy finite start_s < end_s");
        }
    }
};

struct ExternalForcePulse {
    double start_s = 0.0;
    double end_s = 0.0;
    math::Vec3 force_n{};  // expressed in f_i

    void validate() const {
        if (!std::isfinite(start_s) || !std::isfinite(end_s) || end_s <= start_s ||
            !force_n.is_finite()) {
            throw std::domain_error("invalid external force pulse");
        }
    }
};

struct ScenarioConfig {
    physics::CentralBody central_body = physics::vacuum_zero_gravity();
    double dry_mass_kg = 0.0;
    double initial_propellant_mass_kg = 0.0;
    math::Vec3 initial_position_m{};
    math::Vec3 initial_velocity_m_s{};
    physics::EngineSpec engine{};
    std::vector<BurnWindow> burn_windows{};
    std::vector<ExternalForcePulse> external_pulses{};
    IntegratorKind integrator = IntegratorKind::Rk45;
    double rk4_step_s = 1.0;
    std::size_t rk4_max_steps = 1000000;
    physics::Rk45Config rk45{};

    void validate() const {
        central_body.validate();
        if (!std::isfinite(dry_mass_kg) || dry_mass_kg <= 0.0) {
            throw std::domain_error("dry_mass_kg must be finite and greater than zero");
        }
        if (!std::isfinite(initial_propellant_mass_kg) || initial_propellant_mass_kg < 0.0) {
            throw std::domain_error("initial_propellant_mass_kg must be finite and non-negative");
        }
        if (!std::isfinite(dry_mass_kg + initial_propellant_mass_kg)) {
            throw std::overflow_error("initial total mass overflow");
        }
        if (!initial_position_m.is_finite() || !initial_velocity_m_s.is_finite()) {
            throw std::domain_error("initial position and velocity must be finite");
        }
        engine.validate();
        for (const auto& bw : burn_windows) {
            bw.validate();
        }
        for (const auto& ep : external_pulses) {
            ep.validate();
        }
        if (integrator == IntegratorKind::Rk4) {
            if (!std::isfinite(rk4_step_s) || rk4_step_s <= 0.0 || rk4_max_steps == 0) {
                throw std::domain_error("invalid rk4 configuration");
            }
        } else if (!rk45.is_valid()) {
            throw std::domain_error("invalid rk45 configuration");
        }
    }
};

} // namespace warpcad::simulation
