#pragma once

#include "core/math/mat3.hpp"
#include "core/math/vec3.hpp"
#include "physics/dynamics/rigid_body_state.hpp"
#include "physics/dynamics/translational_state.hpp"

#include <cmath>
#include <string>
#include <string_view>
#include <vector>

namespace warpcad::physics {

enum class ControlVolumeStatus {
    Ok,
    InvalidInput,
    NumericalError,
};

enum class NozzleModelKind {
    PointExitApprox,
    UniformCircularFiniteArea,
};

// nozzle exit geometry and positive mass outflow rate (m_dot_e = -m_dot >= 0)
struct NozzleExitFluxSpec {
    math::Vec3 exit_pos_in_s_m{};   // nozzle exit plane center in f_s (m)
    math::Vec3 exit_axis_in_s{};    // exhaust axis in f_s; must be nonzero when exit_radius_m > 0
    double exit_radius_m = 0.0;     // 0 = point-exit approximation; > 0 = uniform circular exit
    double mass_outflow_kg_s = 0.0; // m_dot_e >= 0 (kg/s, strictly positive when burning)

    // derive exhaust axis from thruster force direction (-thrust_dir_in_s)
    static constexpr NozzleExitFluxSpec from_thruster_direction(const math::Vec3& exit_pos_s_m,
                                                                const math::Vec3& thrust_dir_s,
                                                                double exit_radius,
                                                                double mass_outflow) {
        return {exit_pos_s_m, -thrust_dir_s, exit_radius, mass_outflow};
    }
};

struct NozzleTensorResult {
    bool ok = false;
    ControlVolumeStatus status = ControlVolumeStatus::InvalidInput;
    NozzleModelKind model_kind = NozzleModelKind::PointExitApprox;
    math::Mat3 j_nozzle_m2 = math::Mat3::zero(); // positive semidefinite second moment (m^2)
    std::string error{};
};

// input for open-system variable-mass rotational control-volume balance in f_cm
struct ControlVolumeRotationalInput {
    math::Mat3 i_cm_b = math::Mat3::zero();       // inertia tensor about instantaneous com in f_cm (kg*m^2)
    math::Mat3 i_dot_cm_b = math::Mat3::zero();   // body-frame derivative of i_cm_b (kg*m^2/s)
    math::Vec3 com_in_s_m{};                      // instantaneous com offset in f_s (m)
    math::Vec3 omega_b{};                         // body angular velocity in f_cm (rad/s)
    // stored body-fixed reaction-wheel momentum h_w,b (n*m*s); zero when no wheels active
    math::Vec3 wheel_momentum_b_n_m_s{};
    math::Vec3 tau_thrust_b{};                    // net thrust lever-arm torque in f_cm (n*m)
    math::Vec3 tau_rw_b{};                        // net wheel torque applied to spacecraft in f_cm (n*m)
    math::Vec3 tau_ext_b{};                       // net external torque in f_cm (n*m)
    std::vector<NozzleExitFluxSpec> nozzles{};    // active or idle nozzle exit specs
};

struct ControlVolumeRotationalResult {
    bool ok = false;
    ControlVolumeStatus status = ControlVolumeStatus::InvalidInput;
    math::Vec3 omega_dot_b{};                     // angular acceleration in f_cm (rad/s^2)
    math::Vec3 gyroscopic_torque_b{};             // omega x (i_cm * omega + h_w) (n*m)
    math::Vec3 inertia_rate_torque_b{};           // i_dot_cm_b * omega (n*m)
    math::Vec3 flux_torque_b{};                   // sum_k m_dot_e_k * j_nozzle_k * omega (n*m)
    math::Vec3 net_applied_torque_b{};            // tau_thrust + tau_rw + tau_ext (n*m)
    bool has_active_outflow = false;
    bool uses_point_exit_approx = false;
    ConservationTag spin_angular_momentum_tag = ConservationTag::DiagnosticOnly;
    ConservationTag rotational_energy_tag = ConservationTag::DiagnosticOnly;
    std::string_view flow_assumption = "quasi_steady_no_internal_swirl";
    std::string error{};
};

namespace detail {

inline math::Mat3 outer_product(const math::Vec3& a, const math::Vec3& b) {
    math::Mat3 out;
    out(0, 0) = a.x * b.x; out(0, 1) = a.x * b.y; out(0, 2) = a.x * b.z;
    out(1, 0) = a.y * b.x; out(1, 1) = a.y * b.y; out(1, 2) = a.y * b.z;
    out(2, 0) = a.z * b.x; out(2, 1) = a.z * b.y; out(2, 2) = a.z * b.z;
    return out;
}

inline bool is_zero_vec(const math::Vec3& v) {
    return v.x == 0.0 && v.y == 0.0 && v.z == 0.0;
}

inline bool is_zero_mat(const math::Mat3& m) {
    for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
            if (m(r, c) != 0.0) {
                return false;
            }
        }
    }
    return true;
}

} // namespace detail

// compute j_nozzle = j_point + j_area in f_cm (units: m^2)
// j_point = (r_e . r_e) * e3 - r_e * r_e^t
// j_area  = (r_n^2 / 4) * (e3 + n * n^t) for uniform axisymmetric circular exit
inline NozzleTensorResult compute_nozzle_exit_tensor(const NozzleExitFluxSpec& nozzle,
                                                     const math::Vec3& com_in_s_m) {
    NozzleTensorResult out;
    if (!com_in_s_m.is_finite() || !nozzle.exit_pos_in_s_m.is_finite() ||
        !nozzle.exit_axis_in_s.is_finite() || !std::isfinite(nozzle.exit_radius_m) ||
        !std::isfinite(nozzle.mass_outflow_kg_s)) {
        out.status = ControlVolumeStatus::NumericalError;
        out.error = "non-finite nozzle exit specification or com offset";
        return out;
    }
    if (nozzle.exit_radius_m < 0.0) {
        out.status = ControlVolumeStatus::InvalidInput;
        out.error = "nozzle exit_radius_m must be non-negative";
        return out;
    }
    if (nozzle.mass_outflow_kg_s < 0.0) {
        out.status = ControlVolumeStatus::InvalidInput;
        out.error = "nozzle mass_outflow_kg_s must be non-negative";
        return out;
    }

    const math::Vec3 r_e = nozzle.exit_pos_in_s_m - com_in_s_m;
    if (!r_e.is_finite()) {
        out.status = ControlVolumeStatus::NumericalError;
        out.error = "non-finite nozzle exit lever arm";
        return out;
    }

    const math::Mat3 j_point =
        math::Mat3::identity() * r_e.norm_sq() - detail::outer_product(r_e, r_e);
    if (!j_point.is_finite()) {
        out.status = ControlVolumeStatus::NumericalError;
        out.error = "non-finite nozzle point-exit tensor";
        return out;
    }

    if (nozzle.exit_radius_m == 0.0) {
        out.ok = true;
        out.status = ControlVolumeStatus::Ok;
        out.model_kind = NozzleModelKind::PointExitApprox;
        out.j_nozzle_m2 = j_point;
        return out;
    }

    const double axis_norm = nozzle.exit_axis_in_s.norm();
    if (!std::isfinite(axis_norm) || axis_norm <= 1e-12) {
        out.status = ControlVolumeStatus::InvalidInput;
        out.error = "nozzle exit_axis_in_s must be non-zero when exit_radius_m > 0";
        return out;
    }
    const math::Vec3 n_hat = nozzle.exit_axis_in_s / axis_norm;
    const double area_scale = 0.25 * nozzle.exit_radius_m * nozzle.exit_radius_m;
    const math::Mat3 j_area =
        (math::Mat3::identity() + detail::outer_product(n_hat, n_hat)) * area_scale;
    const math::Mat3 j_total = j_point + j_area;
    if (!j_area.is_finite() || !j_total.is_finite()) {
        out.status = ControlVolumeStatus::NumericalError;
        out.error = "non-finite finite-area nozzle exit tensor";
        return out;
    }

    out.ok = true;
    out.status = ControlVolumeStatus::Ok;
    out.model_kind = NozzleModelKind::UniformCircularFiniteArea;
    out.j_nozzle_m2 = j_total;
    return out;
}

// normative phase 4 open-system variable-mass rotational ode in f_cm:
// i_cm * w_dot + w x (i_cm * w + h_w) + i_dot_cm * w + sum(m_dot_e * j_nozzle) * w
//   = tau_thrust + tau_rw + tau_ext
inline ControlVolumeRotationalResult evaluate_control_volume_omega_dot(
    const ControlVolumeRotationalInput& in) {
    ControlVolumeRotationalResult out;

    if (!in.i_cm_b.is_finite() || !in.i_dot_cm_b.is_finite() || !in.com_in_s_m.is_finite() ||
        !in.omega_b.is_finite() || !in.wheel_momentum_b_n_m_s.is_finite() ||
        !in.tau_thrust_b.is_finite() || !in.tau_rw_b.is_finite() || !in.tau_ext_b.is_finite()) {
        out.status = ControlVolumeStatus::NumericalError;
        out.error = "non-finite input in control-volume rotational dynamics";
        return out;
    }

    math::Mat3 i_inv{};
    if (!validate_rigid_inertia(in.i_cm_b, i_inv)) {
        out.status = ControlVolumeStatus::NumericalError;
        out.error = "invalid or ill-conditioned inertia tensor i_cm_b";
        return out;
    }

    if (!in.i_dot_cm_b.is_symmetric(0.0, 1e-10)) {
        out.status = ControlVolumeStatus::InvalidInput;
        out.error = "inertia rate tensor i_dot_cm_b must be symmetric";
        return out;
    }

    math::Mat3 j_flux_total = math::Mat3::zero();
    for (const auto& nozzle : in.nozzles) {
        if (!std::isfinite(nozzle.mass_outflow_kg_s)) {
            out.status = ControlVolumeStatus::NumericalError;
            out.error = "non-finite nozzle mass outflow rate";
            return out;
        }
        if (nozzle.mass_outflow_kg_s < 0.0) {
            out.status = ControlVolumeStatus::InvalidInput;
            out.error = "nozzle mass_outflow_kg_s must be non-negative";
            return out;
        }
        if (nozzle.mass_outflow_kg_s == 0.0) {
            continue;
        }
        const auto nt = compute_nozzle_exit_tensor(nozzle, in.com_in_s_m);
        if (!nt.ok) {
            out.status = nt.status;
            out.error = nt.error;
            return out;
        }
        out.has_active_outflow = true;
        if (nt.model_kind == NozzleModelKind::PointExitApprox) {
            out.uses_point_exit_approx = true;
        }
        j_flux_total = j_flux_total + nt.j_nozzle_m2 * nozzle.mass_outflow_kg_s;
        if (!j_flux_total.is_finite()) {
            out.status = ControlVolumeStatus::NumericalError;
            out.error = "non-finite summed nozzle flux tensor";
            return out;
        }
    }

    const math::Vec3 h_sys_b = in.i_cm_b * in.omega_b + in.wheel_momentum_b_n_m_s;
    const math::Vec3 gyro_b = in.omega_b.cross(h_sys_b);
    const math::Vec3 i_dot_torque_b = in.i_dot_cm_b * in.omega_b;
    const math::Vec3 flux_torque_b = j_flux_total * in.omega_b;
    const math::Vec3 net_tau_b = in.tau_thrust_b + in.tau_rw_b + in.tau_ext_b;
    const math::Vec3 rhs_b = net_tau_b - gyro_b - i_dot_torque_b - flux_torque_b;
    const math::Vec3 omega_dot_b = i_inv * rhs_b;

    if (!h_sys_b.is_finite() || !gyro_b.is_finite() || !i_dot_torque_b.is_finite() ||
        !flux_torque_b.is_finite() || !net_tau_b.is_finite() || !omega_dot_b.is_finite()) {
        out.status = ControlVolumeStatus::NumericalError;
        out.error = "non-finite result in control-volume rotational dynamics";
        return out;
    }

    const bool has_i_dot = !detail::is_zero_mat(in.i_dot_cm_b);
    const bool has_net_tau = !detail::is_zero_vec(net_tau_b);
    const bool has_rw_tau = !detail::is_zero_vec(in.tau_rw_b);
    const bool has_hw = !detail::is_zero_vec(in.wheel_momentum_b_n_m_s);

    // tag spin angular momentum strictly diagnostic during burn, i_dot, or nonzero applied torque
    out.spin_angular_momentum_tag =
        (out.has_active_outflow || has_i_dot || has_net_tau || has_hw)
            ? ConservationTag::DiagnosticOnly
            : ConservationTag::ConservedCheck;
    out.rotational_energy_tag =
        (out.has_active_outflow || has_i_dot || has_net_tau || has_rw_tau)
            ? ConservationTag::DiagnosticOnly
            : ConservationTag::ConservedCheck;

    out.ok = true;
    out.status = ControlVolumeStatus::Ok;
    out.omega_dot_b = omega_dot_b;
    out.gyroscopic_torque_b = gyro_b;
    out.inertia_rate_torque_b = i_dot_torque_b;
    out.flux_torque_b = flux_torque_b;
    out.net_applied_torque_b = net_tau_b;
    return out;
}

} // namespace warpcad::physics
