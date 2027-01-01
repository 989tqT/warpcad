#pragma once

#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "physics/actuators/reaction_wheel.hpp"

#include <cmath>
#include <string>

namespace warpcad::physics {

// explicit coordinate frame for desired angular velocity omega_des
// controller transforms omega_des into f_cm before computing omega_err_b = omega_b - omega_des_b
enum class DesiredRateFrame {
    BodyFcm,     // already expressed in spacecraft body frame f_cm
    DesiredBody, // expressed in desired body frame defined by q_des (d -> i)
    Inertial,    // expressed in inertial frame f_i
};

struct PdAttitudeConfig {
    math::Vec3 kp_n_m{};          // proportional gains (n*m, finite, >= 0)
    math::Vec3 kd_n_m_s_rad{};    // derivative gains (n*m*s/rad, finite, >= 0)
    double max_torque_norm_n_m = 0.0; // 0 = unclamped; > 0 = norm-preserving clamp
};

struct PdAttitudeOutput {
    bool ok = false;
    ActuatorStatus status = ActuatorStatus::InvalidInput;
    math::Quat q_err = math::Quat::identity(); // canonical shortest-arc q_des* * q_bi
    math::Vec3 e_q{};                          // dimensionless vector part [qx, qy, qz]
    math::Vec3 omega_des_b_rad_s{};            // desired rate transformed into f_cm
    math::Vec3 omega_err_b_rad_s{};            // omega_b - omega_des_b in f_cm
    math::Vec3 tau_cmd_b_n_m{};                // commanded control torque in f_cm
    bool saturated = false;
    std::string error{};
};

// canonical shortest-arc sign alignment with deterministic 180-deg tie-break:
// negate when w < 0, or when w == 0 and first nonzero component of (x, y, z) < 0
inline math::Quat canonical_shortest_arc_quat(const math::Quat& q) {
    if (q.w < 0.0) {
        return {-q.w, -q.x, -q.y, -q.z};
    }
    if (q.w == 0.0) {
        const double first_nz = (q.x != 0.0) ? q.x : ((q.y != 0.0) ? q.y : q.z);
        if (first_nz < 0.0) {
            return {-q.w, -q.x, -q.y, -q.z};
        }
    }
    return q;
}

// transform desired angular velocity from declared frame into spacecraft body frame f_cm
inline math::Vec3 desired_rate_to_body_fcm(const math::Vec3& omega_des,
                                           DesiredRateFrame frame,
                                           const math::Quat& q_bi_unit,
                                           const math::Quat& q_err_unit) {
    switch (frame) {
        case DesiredRateFrame::BodyFcm:
            return omega_des;
        case DesiredRateFrame::DesiredBody:
            // q_bd = q_bi* * q_des = (q_des* * q_bi)* = q_err*
            return q_err_unit.inverse_rotate(omega_des);
        case DesiredRateFrame::Inertial:
            return q_bi_unit.inverse_rotate(omega_des);
    }
    return omega_des;
}

// shortest-arc quaternion pd controller in f_cm:
// tau_cmd = -kp * e_q - kd * (omega_b - omega_des_b)
inline PdAttitudeOutput evaluate_pd_attitude_control(
    const PdAttitudeConfig& cfg,
    const math::Quat& q_des,
    const math::Quat& q_bi,
    const math::Vec3& omega_b_rad_s,
    const math::Vec3& omega_des = {},
    DesiredRateFrame omega_des_frame = DesiredRateFrame::BodyFcm) {
    PdAttitudeOutput out;

    if (!cfg.kp_n_m.is_finite() || !cfg.kd_n_m_s_rad.is_finite() ||
        !std::isfinite(cfg.max_torque_norm_n_m) ||
        !q_des.is_finite() || !q_bi.is_finite() ||
        !omega_b_rad_s.is_finite() || !omega_des.is_finite()) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite input in pd attitude controller";
        return out;
    }
    if (cfg.kp_n_m.x < 0.0 || cfg.kp_n_m.y < 0.0 || cfg.kp_n_m.z < 0.0 ||
        cfg.kd_n_m_s_rad.x < 0.0 || cfg.kd_n_m_s_rad.y < 0.0 || cfg.kd_n_m_s_rad.z < 0.0 ||
        cfg.max_torque_norm_n_m < 0.0) {
        out.status = ActuatorStatus::InvalidInput;
        out.error = "pd gains and max_torque_norm_n_m must be non-negative";
        return out;
    }
    if (omega_des_frame != DesiredRateFrame::BodyFcm &&
        omega_des_frame != DesiredRateFrame::DesiredBody &&
        omega_des_frame != DesiredRateFrame::Inertial) {
        out.status = ActuatorStatus::InvalidInput;
        out.error = "invalid desired angular-rate frame";
        return out;
    }

    math::Quat q_des_u{};
    math::Quat q_bi_u{};
    try {
        q_des_u = q_des.normalized();
        q_bi_u = q_bi.normalized();
    } catch (const std::exception& ex) {
        out.status = ActuatorStatus::NumericalError;
        out.error = ex.what();
        return out;
    }

    const math::Quat q_err_raw = (q_des_u.conjugate() * q_bi_u).normalized();
    out.q_err = canonical_shortest_arc_quat(q_err_raw);
    out.e_q = {out.q_err.x, out.q_err.y, out.q_err.z};
    out.omega_des_b_rad_s = desired_rate_to_body_fcm(omega_des, omega_des_frame, q_bi_u, out.q_err);
    out.omega_err_b_rad_s = omega_b_rad_s - out.omega_des_b_rad_s;

    math::Vec3 tau{
        -cfg.kp_n_m.x * out.e_q.x - cfg.kd_n_m_s_rad.x * out.omega_err_b_rad_s.x,
        -cfg.kp_n_m.y * out.e_q.y - cfg.kd_n_m_s_rad.y * out.omega_err_b_rad_s.y,
        -cfg.kp_n_m.z * out.e_q.z - cfg.kd_n_m_s_rad.z * out.omega_err_b_rad_s.z,
    };
    if (!tau.is_finite()) {
        out.status = ActuatorStatus::NumericalError;
        out.error = "non-finite pd control torque";
        return out;
    }

    if (cfg.max_torque_norm_n_m > 0.0) {
        const double tau_norm = tau.norm();
        if (!std::isfinite(tau_norm)) {
            out.status = ActuatorStatus::NumericalError;
            out.error = "non-finite pd torque norm";
            return out;
        }
        if (tau_norm > cfg.max_torque_norm_n_m) {
            tau = tau * (cfg.max_torque_norm_n_m / tau_norm);
            out.saturated = true;
        }
    }

    out.ok = true;
    out.status = ActuatorStatus::Ok;
    out.tau_cmd_b_n_m = tau;
    return out;
}

} // namespace warpcad::physics
