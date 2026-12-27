#pragma once

#include <cmath>
#include <stdexcept>

namespace warpcad::math {

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    constexpr Vec3() = default;
    constexpr Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}

    constexpr Vec3 operator+(const Vec3& r) const { return {x + r.x, y + r.y, z + r.z}; }
    constexpr Vec3 operator-(const Vec3& r) const { return {x - r.x, y - r.y, z - r.z}; }
    constexpr Vec3 operator-() const { return {-x, -y, -z}; }
    constexpr Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    constexpr Vec3 operator/(double s) const { return {x / s, y / s, z / s}; }

    constexpr Vec3& operator+=(const Vec3& r) {
        x += r.x;
        y += r.y;
        z += r.z;
        return *this;
    }

    constexpr Vec3& operator-=(const Vec3& r) {
        x -= r.x;
        y -= r.y;
        z -= r.z;
        return *this;
    }

    constexpr Vec3& operator*=(double s) {
        x *= s;
        y *= s;
        z *= s;
        return *this;
    }

    constexpr double dot(const Vec3& r) const { return x * r.x + y * r.y + z * r.z; }

    constexpr Vec3 cross(const Vec3& r) const {
        return {
            y * r.z - z * r.y,
            z * r.x - x * r.z,
            x * r.y - y * r.x,
        };
    }

    constexpr double norm_sq() const { return dot(*this); }

    double norm() const { return std::sqrt(norm_sq()); }

    bool is_finite() const {
        return std::isfinite(x) && std::isfinite(y) && std::isfinite(z);
    }

    bool is_unit(double tol = 1e-9) const {
        return is_finite() && std::abs(norm() - 1.0) <= tol;
    }

    Vec3 normalized(double min_norm = 1e-12) const {
        const double n = norm();
        if (!std::isfinite(n) || n < min_norm) {
            throw std::domain_error("cannot normalize near-zero or non-finite vec3");
        }
        return *this / n;
    }
};

constexpr Vec3 operator*(double s, const Vec3& v) { return v * s; }

} // namespace warpcad::math
