#pragma once

#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "physics/dynamics/rigid_body_state.hpp"
#include "physics/dynamics/translational_state.hpp"
#include "physics/perturbations/atmospheric_drag.hpp"

#include <cmath>
#include <string>

namespace warpcad::physics {

struct GravityGradientInput {
    std::string body_id = "earth";
    double mu_m3_s2 = 0.0;            // central body gm (m^3/s^2, >= 0)
    double min_radius_m = 0.0;        // surface radius floor (m, > 0 when mu > 0)
    math::Vec3 r_sc_i_m{};            // spacecraft com position in f_i (m)
    math::Vec3 r_body_i_m{};          // body center position in f_i (m)
    math::Quat q_bi = math::Quat::identity(); // body -> inertial quaternion
    math::Mat3 i_cm_b = math::Mat3::zero();   // inertia tensor about com in f_cm (kg*m^2)
};

struct GravityGradientResult {
    bool ok = false;
    PerturbationStatus status = PerturbationStatus::InvalidInput;
    math::Vec3 torque_b_n_m{};
    ConservationTag spin_angular_momentum_tag = ConservationTag::DiagnosticOnly;
    std::string impact_body_id{};
    std::string error{};
};

// overflow/underflow-safe gravity-gradient torque in f_cm:
// tau_gg_b = (3 * mu / r^3) * (r_hat_b x (i_cm_b * r_hat_b))
inline GravityGradientResult evaluate_gravity_gradient_torque(const GravityGradientInput& in) {
    GravityGradientResult out;
    if (!in.r_sc_i_m.is_finite() || !in.r_body_i_m.is_finite() ||
        !in.q_bi.is_finite() || !in.i_cm_b.is_finite() ||
        !std::isfinite(in.mu_m3_s2) || !std::isfinite(in.min_radius_m)) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite input in gravity-gradient torque";
        return out;
    }
    if (in.mu_m3_s2 < 0.0 || (in.mu_m3_s2 > 0.0 && in.min_radius_m <= 0.0) ||
        in.min_radius_m < 0.0) {
        out.status = PerturbationStatus::InvalidInput;
        out.error = "invalid mu_m3_s2 or min_radius_m in gravity-gradient torque";
        return out;
    }
    math::Mat3 i_inv{};
    if (!validate_rigid_inertia(in.i_cm_b, i_inv)) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "invalid inertia tensor in gravity-gradient torque";
        return out;
    }
    if (in.mu_m3_s2 == 0.0) {
        out.ok = true;
        out.status = PerturbationStatus::Ok;
        return out;
    }

    const math::Vec3 r_rel_i = in.r_sc_i_m - in.r_body_i_m;
    if (!r_rel_i.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite body-relative position in gravity-gradient torque";
        return out;
    }
    const double r = std::hypot(r_rel_i.x, r_rel_i.y, r_rel_i.z);
    if (!std::isfinite(r)) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite body distance in gravity-gradient torque";
        return out;
    }
    if (r <= in.min_radius_m) {
        out.status = PerturbationStatus::ImpactOrSingularity;
        out.impact_body_id = in.body_id;
        out.error = "gravity-gradient singularity or impact on body: " + in.body_id;
        return out;
    }

    math::Quat q_u{};
    try {
        q_u = in.q_bi.normalized();
    } catch (const std::exception& ex) {
        out.status = PerturbationStatus::NumericalError;
        out.error = ex.what();
        return out;
    }

    // exact zero for isotropic inertia independent of fma or orientation
    const auto& inertia = in.i_cm_b;
    const double iso = inertia(0, 0);
    if (inertia(1, 1) == iso && inertia(2, 2) == iso &&
        inertia(0, 1) == 0.0 && inertia(0, 2) == 0.0 &&
        inertia(1, 0) == 0.0 && inertia(1, 2) == 0.0 &&
        inertia(2, 0) == 0.0 && inertia(2, 1) == 0.0) {
        out.ok = true;
        out.status = PerturbationStatus::Ok;
        return out;
    }

    const math::Vec3 r_hat_b = q_u.inverse_rotate(r_rel_i / r);
    const math::Vec3 cross_b = r_hat_b.cross(in.i_cm_b * r_hat_b);
    if (!r_hat_b.is_finite() || !cross_b.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite gravity-gradient cross product";
        return out;
    }
    const double cross_norm = std::hypot(cross_b.x, cross_b.y, cross_b.z);
    if (!std::isfinite(cross_norm)) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite gravity-gradient cross-product norm";
        return out;
    }
    // exact zero when cross product vanishes (e.g. exact principal-axis alignment)
    if (cross_norm == 0.0) {
        out.ok = true;
        out.status = PerturbationStatus::Ok;
        return out;
    }

    // exponent-balanced computation of (3 * mu * cross_norm) / r^3 avoids r^3 / r^5 overflow
    int e_mu = 0;
    int e_c = 0;
    int e_r = 0;
    const double m_mu = std::frexp(in.mu_m3_s2, &e_mu);
    const double m_c = std::frexp(cross_norm, &e_c);
    const double m_r = std::frexp(r, &e_r);
    const double m_res = (3.0 * m_mu * m_c) / (m_r * m_r * m_r);
    const int e_res = e_mu + e_c - 3 * e_r;
    const double mag = std::ldexp(m_res, e_res);
    if (!std::isfinite(mag) || mag <= 0.0) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "gravity-gradient torque overflow or unrepresentable underflow";
        return out;
    }

    const math::Vec3 tau_b = (cross_b / cross_norm) * mag;
    if (!tau_b.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite gravity-gradient torque vector";
        return out;
    }

    out.ok = true;
    out.status = PerturbationStatus::Ok;
    out.torque_b_n_m = tau_b;
    return out;
}

} // namespace warpcad::physics
