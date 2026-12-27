#pragma once

#include "core/math/vec3.hpp"

#include <array>
#include <cmath>
#include <cstddef>

namespace warpcad::physics {

// 7-component ode state in f_i: [rx, ry, rz, vx, vy, vz, m_prop]
struct State7 {
    static constexpr std::size_t kDim = 7;

    double rx = 0.0;
    double ry = 0.0;
    double rz = 0.0;
    double vx = 0.0;
    double vy = 0.0;
    double vz = 0.0;
    double m_prop = 0.0;

    constexpr math::Vec3 position() const { return {rx, ry, rz}; }
    constexpr math::Vec3 velocity() const { return {vx, vy, vz}; }

    constexpr std::array<double, kDim> to_array() const {
        return {rx, ry, rz, vx, vy, vz, m_prop};
    }

    static constexpr State7 from_array(const std::array<double, kDim>& a) {
        return {a[0], a[1], a[2], a[3], a[4], a[5], a[6]};
    }

    constexpr double operator[](std::size_t idx) const {
        switch (idx) {
            case 0: return rx;
            case 1: return ry;
            case 2: return rz;
            case 3: return vx;
            case 4: return vy;
            case 5: return vz;
            default: return m_prop;
        }
    }

    constexpr State7 operator+(const State7& r) const {
        return {rx + r.rx, ry + r.ry, rz + r.rz,
                vx + r.vx, vy + r.vy, vz + r.vz, m_prop + r.m_prop};
    }

    constexpr State7 operator-(const State7& r) const {
        return {rx - r.rx, ry - r.ry, rz - r.rz,
                vx - r.vx, vy - r.vy, vz - r.vz, m_prop - r.m_prop};
    }

    constexpr State7 operator*(double s) const {
        return {rx * s, ry * s, rz * s,
                vx * s, vy * s, vz * s, m_prop * s};
    }

    bool is_finite() const {
        return std::isfinite(rx) && std::isfinite(ry) && std::isfinite(rz) &&
               std::isfinite(vx) && std::isfinite(vy) && std::isfinite(vz) &&
               std::isfinite(m_prop);
    }

    double total_mass(double dry_mass_kg) const {
        return dry_mass_kg + m_prop;
    }
};

constexpr State7 operator*(double s, const State7& y) { return y * s; }

enum class ConservationTag {
    ConservedCheck,
    DiagnosticOnly,
};

struct ConservationStatus {
    ConservationTag linear_momentum = ConservationTag::DiagnosticOnly;
    ConservationTag angular_momentum = ConservationTag::DiagnosticOnly;
    ConservationTag orbital_specific_energy = ConservationTag::DiagnosticOnly;
    ConservationTag total_mechanical_energy = ConservationTag::DiagnosticOnly;
};

struct TranslationalTelemetry {
    double time_s = 0.0;
    math::Vec3 position_m{};
    math::Vec3 velocity_m_s{};
    math::Vec3 acceleration_m_s2{};
    math::Vec3 gravity_force_n{};
    math::Vec3 thrust_force_n{};
    math::Vec3 external_force_n{};
    double dry_mass_kg = 0.0;
    double propellant_mass_kg = 0.0;
    double total_mass_kg = 0.0;
    math::Vec3 linear_momentum_kg_m_s{};
    math::Vec3 angular_momentum_kg_m2_s{};
    double orbital_specific_energy_j_kg = 0.0;
    double total_mechanical_energy_j = 0.0;
    ConservationStatus conservation{};
};

} // namespace warpcad::physics
