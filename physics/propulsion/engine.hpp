#pragma once

#include "core/math/vec3.hpp"

#include <cmath>
#include <stdexcept>

namespace warpcad::physics {

struct EngineSpec {
    double max_thrust_vac_n = 0.0;
    double isp_vac_s = 0.0;
    double throttle = 0.0;
    math::Vec3 direction_i{1.0, 0.0, 0.0};  // thrust unit direction expressed in f_i

    void validate() const {
        if (!std::isfinite(max_thrust_vac_n) || max_thrust_vac_n < 0.0) {
            throw std::domain_error("max_thrust_vac_n must be finite and non-negative");
        }
        if (max_thrust_vac_n > 0.0 && (!std::isfinite(isp_vac_s) || isp_vac_s <= 0.0)) {
            throw std::domain_error("isp_vac_s must be finite and positive when thrust > 0");
        }
        if (!std::isfinite(throttle) || throttle < 0.0 || throttle > 1.0) {
            throw std::domain_error("throttle must be finite and in [0, 1]");
        }
        if (!direction_i.is_unit(1e-9)) {
            throw std::domain_error("engine direction_i must be a unit vector");
        }
    }

    double nominal_thrust_n() const {
        return max_thrust_vac_n * throttle;
    }

    bool is_firing(double propellant_mass_kg) const {
        return max_thrust_vac_n > 0.0 && throttle > 0.0 && propellant_mass_kg > 0.0;
    }
};

} // namespace warpcad::physics
