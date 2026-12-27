#pragma once

#include "core/math/vec3.hpp"

#include <cmath>
#include <stdexcept>

namespace warpcad::physics {

struct CentralBody {
    double mu_m3_s2 = 0.0;        // gravitational parameter (0 disables gravity)
    double min_radius_m = 1.0;    // surface/singularity abort floor when mu > 0

    void validate() const {
        if (!std::isfinite(mu_m3_s2) || mu_m3_s2 < 0.0) {
            throw std::domain_error("central body mu must be finite and non-negative");
        }
        if (mu_m3_s2 > 0.0 && (!std::isfinite(min_radius_m) || min_radius_m <= 0.0)) {
            throw std::domain_error("central body min_radius_m must be finite and positive");
        }
    }
};

// earth egm/wgs84 standard gravitational parameter and equatorial radius
constexpr CentralBody earth_j2000() {
    return {3.986004418e14, 6378137.0};
}

constexpr CentralBody vacuum_zero_gravity() {
    return {0.0, 0.0};
}

struct GravityResult {
    bool ok = false;
    math::Vec3 acceleration_m_s2{};
};

// point-mass newtonian gravity acceleration in f_i: a = -mu * r / ||r||^3
inline GravityResult point_mass_gravity(const CentralBody& body, const math::Vec3& r_m) {
    if (!r_m.is_finite()) {
        return {false, {}};
    }
    if (body.mu_m3_s2 == 0.0) {
        return {true, {}};
    }
    const double r = r_m.norm();
    if (!std::isfinite(r) || r <= body.min_radius_m) {
        return {false, {}};
    }
    const double r3 = r * r * r;
    if (!std::isfinite(r3) || r3 <= 0.0) {
        return {false, {}};
    }
    return {true, r_m * (-body.mu_m3_s2 / r3)};
}

} // namespace warpcad::physics
