#pragma once

#include "core/math/mat3.hpp"
#include "core/math/vec3.hpp"
#include "core/units/si_units.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace warpcad::physics {

// classical keplerian orbital elements in right-handed inertial frame f_i
struct OrbitalElements {
    double semi_major_axis_m = std::numeric_limits<double>::quiet_NaN();
    double eccentricity = 0.0;
    double inclination_rad = 0.0;
    double raan_rad = 0.0;
    double arg_perigee_rad = 0.0;
    double true_anomaly_rad = 0.0;
    double apoapsis_m = std::numeric_limits<double>::quiet_NaN();
    double periapsis_m = 0.0;
    double period_s = std::numeric_limits<double>::quiet_NaN();
    bool is_circular = false;
    bool is_equatorial = false;
    bool is_elliptical = false;
    bool is_parabolic = false;
};

struct StatePair {
    math::Vec3 position_m{};
    math::Vec3 velocity_m_s{};
};

inline double wrap_two_pi(double angle_rad) {
    constexpr double kTwoPi = 2.0 * units::kPi;
    double r = std::fmod(angle_rad, kTwoPi);
    if (r < 0.0) {
        r += kTwoPi;
    }
    return r;
}

inline double clamp_unit(double x) {
    if (x > 1.0) return 1.0;
    if (x < -1.0) return -1.0;
    return x;
}

// convert inertial state [r, v] to classical elements
// singular edge cases:
// - circular (e < tol): arg_perigee_rad = 0, true_anomaly_rad measured from node (or +x if equatorial)
// - equatorial (n/h < tol): raan_rad = 0, arg_perigee_rad = longitude of perigee
// - parabolic (|1 - e| < tol): semi_major_axis_m, apoapsis_m, period_s = nan
inline OrbitalElements state_to_elements(const math::Vec3& r_vec,
                                         const math::Vec3& v_vec,
                                         double mu_m3_s2,
                                         double tol = 1e-12) {
    if (!std::isfinite(mu_m3_s2) || mu_m3_s2 <= 0.0) {
        throw std::domain_error("mu must be positive and finite");
    }
    if (!std::isfinite(tol) || tol <= 0.0) {
        throw std::domain_error("tol must be positive and finite");
    }
    if (!r_vec.is_finite() || !v_vec.is_finite()) {
        throw std::domain_error("state vectors must be finite");
    }

    const double r = r_vec.norm();
    const double v2 = v_vec.norm_sq();
    if (r <= 0.0) {
        throw std::domain_error("position norm must be positive");
    }

    const math::Vec3 h_vec = r_vec.cross(v_vec);
    const double h = h_vec.norm();
    if (h <= tol * r * std::sqrt(mu_m3_s2 / r)) {
        throw std::domain_error("degenerate rectilinear orbit (zero angular momentum)");
    }

    const math::Vec3 k_hat{0.0, 0.0, 1.0};
    const math::Vec3 n_vec = k_hat.cross(h_vec);
    const double n = n_vec.norm();

    const double r_dot_v = r_vec.dot(v_vec);
    const math::Vec3 e_vec = ((v2 - mu_m3_s2 / r) * r_vec - r_dot_v * v_vec) / mu_m3_s2;
    const double e = e_vec.norm();
    const double eps = 0.5 * v2 - mu_m3_s2 / r;

    OrbitalElements oe;
    oe.eccentricity = e;
    oe.inclination_rad = std::acos(clamp_unit(h_vec.z / h));
    oe.is_circular = e < tol;
    oe.is_equatorial = (n / h) < tol;

    const bool is_parabolic = std::abs(1.0 - e) < tol;
    oe.is_parabolic = is_parabolic;
    if (!is_parabolic) {
        oe.semi_major_axis_m = -mu_m3_s2 / (2.0 * eps);
        oe.periapsis_m = oe.semi_major_axis_m * (1.0 - e);
        if (e < 1.0) {
            oe.is_elliptical = true;
            oe.apoapsis_m = oe.semi_major_axis_m * (1.0 + e);
            oe.period_s = 2.0 * units::kPi *
                          std::sqrt(oe.semi_major_axis_m * oe.semi_major_axis_m *
                                    oe.semi_major_axis_m / mu_m3_s2);
        }
    } else {
        oe.periapsis_m = (h * h / mu_m3_s2) * 0.5;
    }

    if (!oe.is_equatorial) {
        double omega_big = std::acos(clamp_unit(n_vec.x / n));
        if (n_vec.y < 0.0) {
            omega_big = 2.0 * units::kPi - omega_big;
        }
        oe.raan_rad = wrap_two_pi(omega_big);
    }

    if (!oe.is_circular && !oe.is_equatorial) {
        double omega_small = std::acos(clamp_unit(n_vec.dot(e_vec) / (n * e)));
        if (e_vec.z < 0.0) {
            omega_small = 2.0 * units::kPi - omega_small;
        }
        oe.arg_perigee_rad = wrap_two_pi(omega_small);
    } else if (!oe.is_circular && oe.is_equatorial) {
        // longitude of perigee measured from +x axis
        double lon_p = std::atan2(e_vec.y, e_vec.x);
        if (h_vec.z < 0.0) {
            lon_p = -lon_p;
        }
        oe.arg_perigee_rad = wrap_two_pi(lon_p);
    }

    if (!oe.is_circular) {
        double nu = std::acos(clamp_unit(e_vec.dot(r_vec) / (e * r)));
        if (r_dot_v < 0.0) {
            nu = 2.0 * units::kPi - nu;
        }
        oe.true_anomaly_rad = wrap_two_pi(nu);
    } else if (!oe.is_equatorial) {
        // argument of latitude measured from ascending node
        double u = std::acos(clamp_unit(n_vec.dot(r_vec) / (n * r)));
        if (r_vec.z < 0.0) {
            u = 2.0 * units::kPi - u;
        }
        oe.true_anomaly_rad = wrap_two_pi(u);
    } else {
        // true longitude measured from +x axis
        double lon = std::atan2(r_vec.y, r_vec.x);
        if (h_vec.z < 0.0) {
            lon = -lon;
        }
        oe.true_anomaly_rad = wrap_two_pi(lon);
    }

    return oe;
}

inline math::Mat3 rot_z(double angle_rad) {
    const double c = std::cos(angle_rad);
    const double s = std::sin(angle_rad);
    math::Mat3 m = math::Mat3::identity();
    m(0, 0) = c;  m(0, 1) = -s;
    m(1, 0) = s;  m(1, 1) = c;
    return m;
}

inline math::Mat3 rot_x(double angle_rad) {
    const double c = std::cos(angle_rad);
    const double s = std::sin(angle_rad);
    math::Mat3 m = math::Mat3::identity();
    m(1, 1) = c;  m(1, 2) = -s;
    m(2, 1) = s;  m(2, 2) = c;
    return m;
}

// convert classical elements to inertial state [r, v] via perifocal frame pqw
inline StatePair elements_to_state(double semi_major_axis_m,
                                   double eccentricity,
                                   double inclination_rad,
                                   double raan_rad,
                                   double arg_perigee_rad,
                                   double true_anomaly_rad,
                                   double mu_m3_s2) {
    if (!std::isfinite(mu_m3_s2) || mu_m3_s2 <= 0.0) {
        throw std::domain_error("mu must be positive and finite");
    }
    if (!std::isfinite(eccentricity) || eccentricity < 0.0) {
        throw std::domain_error("eccentricity must be non-negative and finite");
    }
    if (!std::isfinite(semi_major_axis_m)) {
        throw std::domain_error("semi-major axis must be finite");
    }
    if (!std::isfinite(inclination_rad) || !std::isfinite(raan_rad) ||
        !std::isfinite(arg_perigee_rad) || !std::isfinite(true_anomaly_rad)) {
        throw std::domain_error("orbital angles must be finite");
    }
    if (eccentricity < 1.0 && semi_major_axis_m <= 0.0) {
        throw std::domain_error("elliptical semi-major axis must be positive");
    }
    if (eccentricity > 1.0 && semi_major_axis_m >= 0.0) {
        throw std::domain_error("hyperbolic semi-major axis must be negative");
    }
    if (std::abs(1.0 - eccentricity) < 1e-12) {
        throw std::domain_error("parabolic orbit requires semi-latus rectum parameterization");
    }

    const double p = semi_major_axis_m * (1.0 - eccentricity * eccentricity);
    const double denom = 1.0 + eccentricity * std::cos(true_anomaly_rad);
    if (p <= 0.0 || denom <= 0.0) {
        throw std::domain_error("invalid orbital geometry or unreachable true anomaly");
    }

    const double r = p / denom;
    const double cos_nu = std::cos(true_anomaly_rad);
    const double sin_nu = std::sin(true_anomaly_rad);
    const double v_scale = std::sqrt(mu_m3_s2 / p);

    const math::Vec3 r_pqw{r * cos_nu, r * sin_nu, 0.0};
    const math::Vec3 v_pqw{-v_scale * sin_nu, v_scale * (eccentricity + cos_nu), 0.0};

    const math::Mat3 q = rot_z(raan_rad) * rot_x(inclination_rad) * rot_z(arg_perigee_rad);
    return {q * r_pqw, q * v_pqw};
}

} // namespace warpcad::physics
