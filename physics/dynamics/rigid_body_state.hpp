#pragma once

#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "physics/dynamics/translational_state.hpp"
#include "physics/mass_properties/mass_properties.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace warpcad::physics {

enum class RotationalMode {
    ConstantInertia,     // exact rigid-body euler equation (eligible for conserved_check)
    QuasiStaticInertia,  // approximate variable inertia omitting i_dot*w and flux (diagnostic_only)
};

// augmented 6-dof state with dimension 13 + n_tanks:
// [r_cm_i (3), v_cm_i (3), q_bi (4), omega_b (3), tank_masses_kg (n)]
struct AugmentedState {
    static constexpr std::size_t kRigidDim = 13;

    math::Vec3 r_cm_i{};                      // instantaneous com position in f_i (m)
    math::Vec3 v_cm_i{};                      // instantaneous com velocity in f_i (m/s)
    math::Quat q_bi = math::Quat::identity(); // scalar-first unit quaternion (body -> inertial)
    math::Vec3 omega_b{};                     // angular velocity in f_cm (rad/s)
    std::vector<double> tank_masses_kg{};     // per-tank propellant mass (kg)

    std::size_t tank_count() const { return tank_masses_kg.size(); }
    std::size_t dimension() const { return kRigidDim + tank_masses_kg.size(); }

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
            case 12: return omega_b.z;
            default: return tank_masses_kg.at(idx - kRigidDim);
        }
    }

    // return y with same tank count filled with zeros (used for derivatives/buffers)
    static AugmentedState zero_like(const AugmentedState& ref) {
        AugmentedState out;
        out.q_bi = {0.0, 0.0, 0.0, 0.0};
        out.tank_masses_kg.assign(ref.tank_masses_kg.size(), 0.0);
        return out;
    }
};

inline AugmentedState operator+(const AugmentedState& a, const AugmentedState& b) {
    if (a.tank_masses_kg.size() != b.tank_masses_kg.size()) {
        throw std::invalid_argument("augmented state tank dimension mismatch");
    }
    AugmentedState out;
    out.r_cm_i = a.r_cm_i + b.r_cm_i;
    out.v_cm_i = a.v_cm_i + b.v_cm_i;
    out.q_bi = {a.q_bi.w + b.q_bi.w, a.q_bi.x + b.q_bi.x,
                a.q_bi.y + b.q_bi.y, a.q_bi.z + b.q_bi.z};
    out.omega_b = a.omega_b + b.omega_b;
    out.tank_masses_kg.resize(a.tank_masses_kg.size());
    for (std::size_t i = 0; i < a.tank_masses_kg.size(); ++i) {
        out.tank_masses_kg[i] = a.tank_masses_kg[i] + b.tank_masses_kg[i];
    }
    return out;
}

inline AugmentedState operator-(const AugmentedState& a, const AugmentedState& b) {
    if (a.tank_masses_kg.size() != b.tank_masses_kg.size()) {
        throw std::invalid_argument("augmented state tank dimension mismatch");
    }
    AugmentedState out;
    out.r_cm_i = a.r_cm_i - b.r_cm_i;
    out.v_cm_i = a.v_cm_i - b.v_cm_i;
    out.q_bi = {a.q_bi.w - b.q_bi.w, a.q_bi.x - b.q_bi.x,
                a.q_bi.y - b.q_bi.y, a.q_bi.z - b.q_bi.z};
    out.omega_b = a.omega_b - b.omega_b;
    out.tank_masses_kg.resize(a.tank_masses_kg.size());
    for (std::size_t i = 0; i < a.tank_masses_kg.size(); ++i) {
        out.tank_masses_kg[i] = a.tank_masses_kg[i] - b.tank_masses_kg[i];
    }
    return out;
}

inline AugmentedState operator*(double s, const AugmentedState& a) {
    AugmentedState out;
    out.r_cm_i = a.r_cm_i * s;
    out.v_cm_i = a.v_cm_i * s;
    out.q_bi = {a.q_bi.w * s, a.q_bi.x * s, a.q_bi.y * s, a.q_bi.z * s};
    out.omega_b = a.omega_b * s;
    out.tank_masses_kg.resize(a.tank_masses_kg.size());
    for (std::size_t i = 0; i < a.tank_masses_kg.size(); ++i) {
        out.tank_masses_kg[i] = a.tank_masses_kg[i] * s;
    }
    return out;
}

struct RigidBodyConservationStatus {
    ConservationTag linear_momentum = ConservationTag::DiagnosticOnly;
    ConservationTag orbital_angular_momentum = ConservationTag::DiagnosticOnly;
    ConservationTag spin_angular_momentum_inertial = ConservationTag::DiagnosticOnly;
    ConservationTag rotational_kinetic_energy = ConservationTag::DiagnosticOnly;
    ConservationTag orbital_specific_energy = ConservationTag::DiagnosticOnly;
};

struct RigidBodyTelemetry {
    double time_s = 0.0;
    AugmentedState state{};
    double total_mass_kg = 0.0;
    math::Vec3 spin_angular_momentum_i{};
    double rotational_kinetic_energy_j = 0.0;
    math::Vec3 orbital_angular_momentum_i{};
    double orbital_specific_energy_j_kg = 0.0;
    double max_quat_norm_drift = 0.0;
    RotationalMode rotational_mode = RotationalMode::ConstantInertia;
    RigidBodyConservationStatus conservation{};
};

// validate symmetric positive-definite rigid-body inertia tensor and compute inverse
// conditioning limit: rejects tensors with eig_min <= 1e-11 * max_abs_entry
inline bool validate_rigid_inertia(const math::Mat3& i_cm, math::Mat3& i_inv_out) {
    if (!i_cm.is_finite() || !i_cm.is_symmetric(0.0, 1e-10)) {
        return false;
    }
    const double scale = i_cm.max_abs_entry();
    if (scale <= 0.0) {
        return false;
    }
    std::array<double, 3> eig{};
    try {
        eig = i_cm.symmetric_eigenvalues(0.0, 1e-10);
    } catch (const std::exception&) {
        return false;
    }
    const double tol = 1e-11 * scale;
    // strict positive definiteness and triangle inequality required for invertible rigid inertia
    if (eig[0] <= tol || eig[2] > eig[0] + eig[1] + tol) {
        return false;
    }
    try {
        i_inv_out = i_cm.inverse(1e-30);
    } catch (const std::exception&) {
        return false;
    }
    return i_inv_out.is_finite();
}

// constant-inertia euler rotational acceleration in f_cm:
// omega_dot = i_inv * (tau_b - omega_b cross (i_cm * omega_b))
inline math::Vec3 rigid_body_omega_dot(const math::Mat3& i_cm,
                                       const math::Mat3& i_inv,
                                       const math::Vec3& omega_b,
                                       const math::Vec3& tau_b = {}) {
    const math::Vec3 l_b = i_cm * omega_b;
    return i_inv * (tau_b - omega_b.cross(l_b));
}

inline double rotational_kinetic_energy_j(const math::Mat3& i_cm, const math::Vec3& omega_b) {
    return 0.5 * omega_b.dot(i_cm * omega_b);
}

inline math::Vec3 spin_angular_momentum_inertial(const math::Quat& q_bi,
                                                 const math::Mat3& i_cm,
                                                 const math::Vec3& omega_b) {
    return q_bi.rotate(i_cm * omega_b);
}

} // namespace warpcad::physics
