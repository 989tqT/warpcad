#pragma once

#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "physics/dynamics/translational_state.hpp"

#include <cmath>
#include <string>

namespace warpcad::physics {

enum class PerturbationStatus {
    Ok,
    ImpactOrSingularity,
    InvalidInput,
    NumericalError,
};

// exponential co-rotating atmosphere drag model in general barycentric f_i
struct ExponentialAtmosphereConfig {
    bool enabled = false;             // false = strict vacuum mode (zero drag)
    std::string body_id = "earth";
    double eq_radius_m = 6378137.0;   // planet equatorial radius floor (m)
    double rho_ref_kg_m3 = 0.0;       // reference density at h_ref_m (kg/m^3)
    double h_ref_m = 0.0;             // reference altitude (m)
    double scale_height_m = 1.0;      // atmospheric scale height (m, > 0)
    double h_max_cutoff_m = 1.0e6;    // hard vacuum cutoff altitude (m, >= 0)
    math::Vec3 planet_omega_i_rad_s{}; // planet spin vector in f_i (rad/s)
};

struct AtmosphericDragInput {
    ExponentialAtmosphereConfig atmosphere{};
    math::Vec3 r_sc_i_m{};            // spacecraft com position in f_i (m)
    math::Vec3 v_sc_i_m_s{};          // spacecraft com velocity in f_i (m/s)
    math::Vec3 r_planet_i_m{};        // planet center position in f_i (m)
    math::Vec3 v_planet_i_m_s{};      // planet center velocity in f_i (m/s)
    double cd = 0.0;                  // drag coefficient (>= 0)
    double area_m2 = 0.0;             // reference cross-sectional area (m^2, >= 0)
    double mass_kg = 0.0;             // total spacecraft mass (kg, > 0)
    math::Quat q_bi = math::Quat::identity(); // body -> inertial quaternion (used for torque)
    math::Vec3 r_cp_in_s_m{};         // center of pressure in f_s (m)
    math::Vec3 com_in_s_m{};          // instantaneous com in f_s (m)
};

struct AtmosphericDragResult {
    bool ok = false;
    PerturbationStatus status = PerturbationStatus::InvalidInput;
    bool active = false;              // true when enabled and 0 < h <= h_max_cutoff_m
    double altitude_m = 0.0;
    double density_kg_m3 = 0.0;
    math::Vec3 v_rel_i_m_s{};
    math::Vec3 acceleration_i_m_s2{};
    math::Vec3 torque_b_n_m{};
    ConservationTag energy_tag = ConservationTag::DiagnosticOnly;
    ConservationTag momentum_tag = ConservationTag::DiagnosticOnly;
    std::string impact_body_id{};
    std::string error{};
};

// evaluate general barycentric co-rotating atmospheric drag:
// v_rel = (v_sc - v_p) - omega_p x (r_sc - r_p)
// a_drag = -0.5 * rho(h) * (cd * a / m) * ||v_rel|| * v_rel
inline AtmosphericDragResult evaluate_exponential_drag(const AtmosphericDragInput& in) {
    AtmosphericDragResult out;
    const auto& atm = in.atmosphere;

    if (!in.r_sc_i_m.is_finite() || !in.v_sc_i_m_s.is_finite() ||
        !in.r_planet_i_m.is_finite() || !in.v_planet_i_m_s.is_finite() ||
        !atm.planet_omega_i_rad_s.is_finite() || !in.q_bi.is_finite() ||
        !in.r_cp_in_s_m.is_finite() || !in.com_in_s_m.is_finite() ||
        !std::isfinite(in.cd) || !std::isfinite(in.area_m2) || !std::isfinite(in.mass_kg) ||
        !std::isfinite(atm.eq_radius_m) || !std::isfinite(atm.rho_ref_kg_m3) ||
        !std::isfinite(atm.h_ref_m) || !std::isfinite(atm.scale_height_m) ||
        !std::isfinite(atm.h_max_cutoff_m)) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite input in atmospheric drag";
        return out;
    }
    if (in.cd < 0.0 || in.area_m2 < 0.0 || in.mass_kg <= 0.0) {
        out.status = PerturbationStatus::InvalidInput;
        out.error = "drag cd and area_m2 must be >= 0 and mass_kg > 0";
        return out;
    }
    if (!atm.enabled) {
        out.ok = true;
        out.status = PerturbationStatus::Ok;
        out.active = false;
        return out;
    }
    if (atm.eq_radius_m <= 0.0 || atm.rho_ref_kg_m3 < 0.0 ||
        atm.scale_height_m <= 0.0 || atm.h_max_cutoff_m < 0.0) {
        out.status = PerturbationStatus::InvalidInput;
        out.error = "invalid exponential atmosphere parameters";
        return out;
    }

    const math::Vec3 r_rel = in.r_sc_i_m - in.r_planet_i_m;
    const math::Vec3 v_sc_rel_p = in.v_sc_i_m_s - in.v_planet_i_m_s;
    if (!r_rel.is_finite() || !v_sc_rel_p.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite planet-relative state in atmospheric drag";
        return out;
    }

    const double dist = std::hypot(r_rel.x, r_rel.y, r_rel.z);
    if (!std::isfinite(dist)) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite planet distance in atmospheric drag";
        return out;
    }
    const double h = dist - atm.eq_radius_m;
    out.altitude_m = h;

    if (h <= 0.0) {
        out.status = PerturbationStatus::ImpactOrSingularity;
        out.impact_body_id = atm.body_id;
        out.error = "atmospheric drag altitude <= 0 on body: " + atm.body_id;
        return out;
    }

    // strict vacuum cutoff above h_max_cutoff_m (no exponential tail)
    if (h > atm.h_max_cutoff_m || atm.rho_ref_kg_m3 == 0.0) {
        out.ok = true;
        out.status = PerturbationStatus::Ok;
        out.active = false;
        return out;
    }

    const double exponent = -(h - atm.h_ref_m) / atm.scale_height_m;
    const double rho = atm.rho_ref_kg_m3 * std::exp(exponent);
    if (!std::isfinite(exponent) || !std::isfinite(rho) || rho < 0.0) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite atmospheric density";
        return out;
    }

    const math::Vec3 v_rot = atm.planet_omega_i_rad_s.cross(r_rel);
    const math::Vec3 v_rel = v_sc_rel_p - v_rot;
    if (!v_rot.is_finite() || !v_rel.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite co-rotating relative velocity";
        return out;
    }
    const double v_rel_norm = std::hypot(v_rel.x, v_rel.y, v_rel.z);
    if (!std::isfinite(v_rel_norm)) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite relative wind speed";
        return out;
    }

    const double coeff = -0.5 * rho * ((in.cd * in.area_m2) / in.mass_kg) * v_rel_norm;
    const math::Vec3 accel_i = v_rel * coeff;
    if (!std::isfinite(coeff) || !accel_i.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite drag acceleration";
        return out;
    }

    math::Vec3 tau_b{0.0, 0.0, 0.0};
    const math::Vec3 lever_s = in.r_cp_in_s_m - in.com_in_s_m;
    if (!lever_s.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite drag center-of-pressure lever arm";
        return out;
    }
    if (lever_s.x != 0.0 || lever_s.y != 0.0 || lever_s.z != 0.0) {
        math::Quat q_u{};
        try {
            q_u = in.q_bi.normalized();
        } catch (const std::exception& ex) {
            out.status = PerturbationStatus::NumericalError;
            out.error = ex.what();
            return out;
        }
        const math::Vec3 f_b = q_u.inverse_rotate(accel_i * in.mass_kg);
        tau_b = lever_s.cross(f_b);
        if (!f_b.is_finite() || !tau_b.is_finite()) {
            out.status = PerturbationStatus::NumericalError;
            out.error = "non-finite drag torque";
            return out;
        }
    }

    out.ok = true;
    out.status = PerturbationStatus::Ok;
    out.active = true;
    out.density_kg_m3 = rho;
    out.v_rel_i_m_s = v_rel;
    out.acceleration_i_m_s2 = accel_i;
    out.torque_b_n_m = tau_b;
    out.energy_tag = ConservationTag::DiagnosticOnly;
    out.momentum_tag = ConservationTag::DiagnosticOnly;
    return out;
}

} // namespace warpcad::physics
