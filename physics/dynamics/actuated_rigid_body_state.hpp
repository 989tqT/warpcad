#pragma once

#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace warpcad::physics {

// phase 4 extended 6-dof state with dimension 13 + n_tanks + n_wheels
// separate from phase 2 augmentedstate to preserve backward compatibility
struct ActuatedRigidBodyState {
    static constexpr std::size_t kRigidDim = 13;

    math::Vec3 r_cm_i{};                      // instantaneous com position in f_i (m)
    math::Vec3 v_cm_i{};                      // instantaneous com velocity in f_i (m/s)
    math::Quat q_bi = math::Quat::identity(); // scalar-first unit quaternion (body -> inertial)
    math::Vec3 omega_b{};                     // angular velocity in f_cm (rad/s)
    std::vector<double> tank_masses_kg{};     // per-tank propellant mass (kg)
    std::vector<double> wheel_momenta_n_m_s{}; // per-wheel relative angular momentum h_w (n*m*s)

    std::size_t tank_count() const { return tank_masses_kg.size(); }
    std::size_t wheel_count() const { return wheel_momenta_n_m_s.size(); }
    std::size_t dimension() const {
        return kRigidDim + tank_masses_kg.size() + wheel_momenta_n_m_s.size();
    }

    double total_propellant_mass_kg() const {
        double sum = 0.0;
        for (double m : tank_masses_kg) {
            if (!std::isfinite(m)) {
                throw std::overflow_error("non-finite tank propellant mass");
            }
            sum += m;
            if (!std::isfinite(sum)) {
                throw std::overflow_error("total propellant mass overflow");
            }
        }
        return sum;
    }

    bool is_finite() const {
        if (!r_cm_i.is_finite() || !v_cm_i.is_finite() ||
            !q_bi.is_finite() || !omega_b.is_finite()) {
            return false;
        }
        for (double m : tank_masses_kg) {
            if (!std::isfinite(m)) {
                return false;
            }
        }
        for (double h : wheel_momenta_n_m_s) {
            if (!std::isfinite(h)) {
                return false;
            }
        }
        return true;
    }

    bool has_non_negative_tanks() const {
        for (double m : tank_masses_kg) {
            if (!std::isfinite(m) || m < 0.0) {
                return false;
            }
        }
        return true;
    }

    double at(std::size_t idx) const {
        if (idx < kRigidDim) {
            switch (idx) {
                case 0: return r_cm_i.x;
                case 1: return r_cm_i.y;
                case 2: return r_cm_i.z;
                case 3: return v_cm_i.x;
                case 4: return v_cm_i.y;
                case 5: return v_cm_i.z;
                case 6: return q_bi.w;
                case 7: return q_bi.x;
                case 8: return q_bi.y;
                case 9: return q_bi.z;
                case 10: return omega_b.x;
                case 11: return omega_b.y;
                default: return omega_b.z;
            }
        }
        const std::size_t rel = idx - kRigidDim;
        if (rel < tank_masses_kg.size()) {
            return tank_masses_kg[rel];
        }
        return wheel_momenta_n_m_s.at(rel - tank_masses_kg.size());
    }

    static ActuatedRigidBodyState zero_like(const ActuatedRigidBodyState& ref) {
        ActuatedRigidBodyState out;
        out.q_bi = {0.0, 0.0, 0.0, 0.0};
        out.tank_masses_kg.assign(ref.tank_masses_kg.size(), 0.0);
        out.wheel_momenta_n_m_s.assign(ref.wheel_momenta_n_m_s.size(), 0.0);
        return out;
    }
};

inline ActuatedRigidBodyState operator+(const ActuatedRigidBodyState& a,
                                        const ActuatedRigidBodyState& b) {
    if (a.tank_masses_kg.size() != b.tank_masses_kg.size() ||
        a.wheel_momenta_n_m_s.size() != b.wheel_momenta_n_m_s.size()) {
        throw std::invalid_argument("actuated rigid-body state dimension mismatch");
    }
    ActuatedRigidBodyState out;
    out.r_cm_i = a.r_cm_i + b.r_cm_i;
    out.v_cm_i = a.v_cm_i + b.v_cm_i;
    out.q_bi = {a.q_bi.w + b.q_bi.w, a.q_bi.x + b.q_bi.x,
                a.q_bi.y + b.q_bi.y, a.q_bi.z + b.q_bi.z};
    out.omega_b = a.omega_b + b.omega_b;
    out.tank_masses_kg.resize(a.tank_masses_kg.size());
    for (std::size_t i = 0; i < a.tank_masses_kg.size(); ++i) {
        out.tank_masses_kg[i] = a.tank_masses_kg[i] + b.tank_masses_kg[i];
    }
    out.wheel_momenta_n_m_s.resize(a.wheel_momenta_n_m_s.size());
    for (std::size_t i = 0; i < a.wheel_momenta_n_m_s.size(); ++i) {
        out.wheel_momenta_n_m_s[i] = a.wheel_momenta_n_m_s[i] + b.wheel_momenta_n_m_s[i];
    }
    return out;
}

inline ActuatedRigidBodyState operator-(const ActuatedRigidBodyState& a,
                                        const ActuatedRigidBodyState& b) {
    if (a.tank_masses_kg.size() != b.tank_masses_kg.size() ||
        a.wheel_momenta_n_m_s.size() != b.wheel_momenta_n_m_s.size()) {
        throw std::invalid_argument("actuated rigid-body state dimension mismatch");
    }
    ActuatedRigidBodyState out;
    out.r_cm_i = a.r_cm_i - b.r_cm_i;
    out.v_cm_i = a.v_cm_i - b.v_cm_i;
    out.q_bi = {a.q_bi.w - b.q_bi.w, a.q_bi.x - b.q_bi.x,
                a.q_bi.y - b.q_bi.y, a.q_bi.z - b.q_bi.z};
    out.omega_b = a.omega_b - b.omega_b;
    out.tank_masses_kg.resize(a.tank_masses_kg.size());
    for (std::size_t i = 0; i < a.tank_masses_kg.size(); ++i) {
        out.tank_masses_kg[i] = a.tank_masses_kg[i] - b.tank_masses_kg[i];
    }
    out.wheel_momenta_n_m_s.resize(a.wheel_momenta_n_m_s.size());
    for (std::size_t i = 0; i < a.wheel_momenta_n_m_s.size(); ++i) {
        out.wheel_momenta_n_m_s[i] = a.wheel_momenta_n_m_s[i] - b.wheel_momenta_n_m_s[i];
    }
    return out;
}

inline ActuatedRigidBodyState operator*(double s, const ActuatedRigidBodyState& a) {
    ActuatedRigidBodyState out;
    out.r_cm_i = a.r_cm_i * s;
    out.v_cm_i = a.v_cm_i * s;
    out.q_bi = {a.q_bi.w * s, a.q_bi.x * s, a.q_bi.y * s, a.q_bi.z * s};
    out.omega_b = a.omega_b * s;
    out.tank_masses_kg.resize(a.tank_masses_kg.size());
    for (std::size_t i = 0; i < a.tank_masses_kg.size(); ++i) {
        out.tank_masses_kg[i] = a.tank_masses_kg[i] * s;
    }
    out.wheel_momenta_n_m_s.resize(a.wheel_momenta_n_m_s.size());
    for (std::size_t i = 0; i < a.wheel_momenta_n_m_s.size(); ++i) {
        out.wheel_momenta_n_m_s[i] = a.wheel_momenta_n_m_s[i] * s;
    }
    return out;
}

} // namespace warpcad::physics
