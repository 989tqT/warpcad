#pragma once

#include "core/math/vec3.hpp"
#include "core/units/si_units.hpp"
#include "physics/dynamics/translational_state.hpp"
#include "physics/perturbations/atmospheric_drag.hpp"

#include <cmath>
#include <string>
#include <string_view>
#include <vector>

namespace warpcad::physics {

// iau 2015 resolution b3 nominal solar constant and exact speed of light
constexpr double kSolarIrradiance1AuW_m2 = 1361.0;
constexpr double kSpeedOfLightM_s = 299792458.0;
constexpr double kSolarRadiationPressure1AuN_m2 = kSolarIrradiance1AuW_m2 / kSpeedOfLightM_s;

struct OccultingBodySpec {
    std::string id{};
    math::Vec3 position_i_m{};
    double radius_m = 0.0; // > 0
};

struct SrpInput {
    bool enabled = false;
    math::Vec3 r_sc_i_m{};            // spacecraft position in f_i (m)
    math::Vec3 r_sun_i_m{};           // sun position in f_i (m)
    double reflectivity_cr = 1.0;     // c_r in [0, 2] (1 = absorber, 2 = specular)
    double area_m2 = 0.0;             // sunlit cross-sectional area (m^2, >= 0)
    double mass_kg = 0.0;             // total spacecraft mass (kg, > 0)
    std::vector<OccultingBodySpec> occulting_bodies{};
};

struct SrpResult {
    bool ok = false;
    PerturbationStatus status = PerturbationStatus::InvalidInput;
    bool in_shadow = false;
    double shadow_factor = 1.0;       // 0 in cylindrical umbra, 1 in sunlight
    std::string occulted_by_id{};
    std::string_view shadow_model = "cylindrical_umbra";
    math::Vec3 acceleration_i_m_s2{};
    ConservationTag energy_tag = ConservationTag::DiagnosticOnly;
    std::string impact_body_id{};
    std::string error{};
};

// cannonball solar radiation pressure with cylindrical umbra occultation check
// penumbra transitions are intentionally deferred in phase 4
inline SrpResult evaluate_solar_radiation_pressure(const SrpInput& in) {
    SrpResult out;
    if (!in.r_sc_i_m.is_finite() || !in.r_sun_i_m.is_finite() ||
        !std::isfinite(in.reflectivity_cr) || !std::isfinite(in.area_m2) ||
        !std::isfinite(in.mass_kg)) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite input in solar radiation pressure";
        return out;
    }
    if (in.reflectivity_cr < 0.0 || in.reflectivity_cr > 2.0 ||
        in.area_m2 < 0.0 || in.mass_kg <= 0.0) {
        out.status = PerturbationStatus::InvalidInput;
        out.error = "srp requires c_r in [0, 2], area_m2 >= 0, and mass_kg > 0";
        return out;
    }
    if (!in.enabled || in.area_m2 == 0.0 || in.reflectivity_cr == 0.0) {
        out.ok = true;
        out.status = PerturbationStatus::Ok;
        return out;
    }

    const math::Vec3 d_sun = in.r_sc_i_m - in.r_sun_i_m;
    if (!d_sun.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite sun-to-spacecraft displacement";
        return out;
    }
    const double d_sun_norm = std::hypot(d_sun.x, d_sun.y, d_sun.z);
    if (!std::isfinite(d_sun_norm) || d_sun_norm <= 0.0) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "zero or non-finite sun-to-spacecraft distance";
        return out;
    }

    // check all occulting bodies for surface impact and cylindrical umbra
    for (const auto& body : in.occulting_bodies) {
        if (body.id.empty() || !std::isfinite(body.radius_m) || body.radius_m <= 0.0) {
            out.status = PerturbationStatus::InvalidInput;
            out.error = "invalid occulting body id or radius_m";
            return out;
        }
        if (!body.position_i_m.is_finite()) {
            out.status = PerturbationStatus::NumericalError;
            out.error = "non-finite occulting body position for id: " + body.id;
            return out;
        }

        const math::Vec3 p = in.r_sc_i_m - body.position_i_m;
        const math::Vec3 s = in.r_sun_i_m - body.position_i_m;
        if (!p.is_finite() || !s.is_finite()) {
            out.status = PerturbationStatus::NumericalError;
            out.error = "non-finite occultation vector for id: " + body.id;
            return out;
        }
        const double p_norm = std::hypot(p.x, p.y, p.z);
        const double s_norm = std::hypot(s.x, s.y, s.z);
        if (!std::isfinite(p_norm) || !std::isfinite(s_norm) || s_norm <= 0.0) {
            out.status = PerturbationStatus::NumericalError;
            out.error = "invalid occultation distance for id: " + body.id;
            return out;
        }
        if (p_norm <= body.radius_m) {
            out.status = PerturbationStatus::ImpactOrSingularity;
            out.impact_body_id = body.id;
            out.error = "srp spacecraft inside occulting body: " + body.id;
            return out;
        }

        const math::Vec3 s_hat = s / s_norm;
        const double proj = p.dot(s_hat);
        if (!std::isfinite(proj)) {
            out.status = PerturbationStatus::NumericalError;
            out.error = "non-finite shadow projection for id: " + body.id;
            return out;
        }
        if (proj < 0.0) {
            const math::Vec3 perp = p - s_hat * proj;
            const double perp_norm = std::hypot(perp.x, perp.y, perp.z);
            if (!std::isfinite(perp_norm)) {
                out.status = PerturbationStatus::NumericalError;
                out.error = "non-finite perpendicular shadow distance for id: " + body.id;
                return out;
            }
            if (perp_norm < body.radius_m) {
                out.in_shadow = true;
                out.shadow_factor = 0.0;
                out.occulted_by_id = body.id;
            }
        }
    }

    if (out.in_shadow) {
        out.ok = true;
        out.status = PerturbationStatus::Ok;
        out.acceleration_i_m_s2 = {0.0, 0.0, 0.0};
        return out;
    }

    const double au_ratio = units::kAstronomicalUnitM / d_sun_norm;
    const double area_over_mass = in.area_m2 / in.mass_kg;
    const double a_mag =
        kSolarRadiationPressure1AuN_m2 * (au_ratio * au_ratio) * in.reflectivity_cr * area_over_mass;
    const math::Vec3 accel_i = (d_sun / d_sun_norm) * a_mag;
    if (!std::isfinite(au_ratio) || !std::isfinite(area_over_mass) ||
        !std::isfinite(a_mag) || !accel_i.is_finite()) {
        out.status = PerturbationStatus::NumericalError;
        out.error = "non-finite srp acceleration";
        return out;
    }

    out.ok = true;
    out.status = PerturbationStatus::Ok;
    out.acceleration_i_m_s2 = accel_i;
    return out;
}

} // namespace warpcad::physics
