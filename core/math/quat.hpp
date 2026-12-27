#pragma once

#include "core/math/mat3.hpp"
#include "core/math/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace warpcad::math {

// scalar-first unit hamilton quaternion q_bi mapping body vector to inertial frame
struct Quat {
    double w = 1.0;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    constexpr Quat() = default;
    constexpr Quat(double w_, double x_, double y_, double z_) : w(w_), x(x_), y(y_), z(z_) {}

    static constexpr Quat identity() { return Quat{1.0, 0.0, 0.0, 0.0}; }

    static Quat from_axis_angle(const Vec3& axis, double angle_rad) {
        const Vec3 u = axis.normalized();
        const double half = 0.5 * angle_rad;
        const double s = std::sin(half);
        return Quat{std::cos(half), u.x * s, u.y * s, u.z * s};
    }

    constexpr double norm_sq() const { return w * w + x * x + y * y + z * z; }

    double norm() const { return std::sqrt(norm_sq()); }

    bool is_finite() const {
        return std::isfinite(w) && std::isfinite(x) && std::isfinite(y) && std::isfinite(z);
    }

    bool is_unit(double tol = 1e-9) const {
        return is_finite() && std::abs(norm() - 1.0) <= tol;
    }

    constexpr Quat conjugate() const { return {w, -x, -y, -z}; }

    Quat normalized(double min_norm = 1e-12) const {
        const double n = norm();
        if (!std::isfinite(n) || n < min_norm) {
            throw std::domain_error("cannot normalize near-zero or non-finite quaternion");
        }
        return {w / n, x / n, y / n, z / n};
    }

    constexpr double dot(const Quat& q) const {
        return w * q.w + x * q.x + y * q.y + z * q.z;
    }

    // hamilton product
    constexpr Quat operator*(const Quat& r) const {
        return {
            w * r.w - x * r.x - y * r.y - z * r.z,
            w * r.x + x * r.w + y * r.z - z * r.y,
            w * r.y - x * r.z + y * r.w + z * r.x,
            w * r.z + x * r.y - y * r.x + z * r.w,
        };
    }

    // rotate body vector into inertial frame using q_bi
    Vec3 rotate(const Vec3& v) const {
        const Quat q = normalized();
        const Quat p{0.0, v.x, v.y, v.z};
        const Quat out = q * p * q.conjugate();
        return {out.x, out.y, out.z};
    }

    // rotate inertial vector into body frame using q_bi*
    Vec3 inverse_rotate(const Vec3& v) const {
        return conjugate().rotate(v);
    }

    // rotation matrix r_bi satisfying v_i = r_bi * v_b
    Mat3 to_mat3() const {
        const Quat q = normalized();
        const double xx = q.x * q.x;
        const double yy = q.y * q.y;
        const double zz = q.z * q.z;
        const double xy = q.x * q.y;
        const double xz = q.x * q.z;
        const double yz = q.y * q.z;
        const double wx = q.w * q.x;
        const double wy = q.w * q.y;
        const double wz = q.w * q.z;

        Mat3 r;
        r(0, 0) = 1.0 - 2.0 * (yy + zz);
        r(0, 1) = 2.0 * (xy - wz);
        r(0, 2) = 2.0 * (xz + wy);
        r(1, 0) = 2.0 * (xy + wz);
        r(1, 1) = 1.0 - 2.0 * (xx + zz);
        r(1, 2) = 2.0 * (yz - wx);
        r(2, 0) = 2.0 * (xz - wy);
        r(2, 1) = 2.0 * (yz + wx);
        r(2, 2) = 1.0 - 2.0 * (xx + yy);
        return r;
    }

    // q_dot = 0.5 * q_bi * [0, omega_b]
    constexpr Quat derivative_from_body_omega(const Vec3& omega_b) const {
        const Quat pure{0.0, omega_b.x, omega_b.y, omega_b.z};
        const Quat p = (*this) * pure;
        return {0.5 * p.w, 0.5 * p.x, 0.5 * p.y, 0.5 * p.z};
    }

    // shortest-arc angular error in rad accounting for q and -q double cover
    double angular_error_rad(const Quat& other) const {
        const Quat a = normalized();
        const Quat b = other.normalized();
        const double c = std::min(1.0, std::abs(a.dot(b)));
        return 2.0 * std::acos(c);
    }
};

} // namespace warpcad::math
