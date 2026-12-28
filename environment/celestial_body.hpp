#pragma once

#include <cmath>
#include <stdexcept>
#include <string>

namespace warpcad::environment {

// celestial body physical record in si units with separate gm and radius provenance
// visual scaling in future ui layers must never override mu_m3_s2 or min_radius_m
struct CelestialBodySpec {
    std::string id{};
    std::string name{};
    double mu_m3_s2 = 0.0;        // gravitational parameter gm (m^3/s^2)
    double min_radius_m = 0.0;    // equatorial or mean radius floor (m)
    std::string gm_source{};      // e.g. "JPL_DE440", "EGM_LEGACY_P1", "custom"
    std::string gm_version{};     // e.g. "DE440", "legacy_p1", "custom_v1"
    std::string radius_source{};  // e.g. "WGS84", "NASA_PLANETARY_FACT_SHEET", "custom"
    std::string radius_version{}; // e.g. "WGS84", "fact_sheet", "custom_v1"
    bool is_system_gm = false;    // true when mu includes natural satellites (mars/jupiter system)

    void validate() const {
        if (id.empty() || name.empty()) {
            throw std::domain_error("celestial body id and name must not be empty");
        }
        if (!std::isfinite(mu_m3_s2) || mu_m3_s2 < 0.0) {
            throw std::domain_error("celestial body mu_m3_s2 must be finite and non-negative");
        }
        if (mu_m3_s2 > 0.0 && (!std::isfinite(min_radius_m) || min_radius_m <= 0.0)) {
            throw std::domain_error("celestial body min_radius_m must be finite and positive when mu > 0");
        }
        if (!std::isfinite(min_radius_m) || min_radius_m < 0.0) {
            throw std::domain_error("celestial body min_radius_m must be finite and non-negative");
        }
        if (gm_source.empty() || gm_version.empty() ||
            radius_source.empty() || radius_version.empty()) {
            throw std::domain_error("celestial body gm and radius provenance must not be empty");
        }
    }
};

// nasa jpl de440 gms (ssd.jpl.nasa.gov/astro_par.html) with explicit radius provenance
inline CelestialBodySpec sun_de440() {
    return {"sun", "Sun", 1.327124400412794e20, 695700000.0,
            "JPL_DE440", "DE440", "NASA_PLANETARY_FACT_SHEET", "nominal_mean", false};
}

inline CelestialBodySpec earth_de440() {
    return {"earth", "Earth", 3.98600435507e14, 6378137.0,
            "JPL_DE440", "DE440", "WGS84", "WGS84_equatorial", false};
}

// legacy phase 1 compatibility constant (matches physics::earth_j2000(); not de440)
inline CelestialBodySpec earth_legacy_p1() {
    return {"earth_legacy_p1", "Earth (Legacy Phase 1)", 3.986004418e14, 6378137.0,
            "EGM_LEGACY_P1", "legacy_p1", "WGS84", "WGS84_equatorial", false};
}

inline CelestialBodySpec moon_de440() {
    return {"moon", "Moon", 4.902800118e12, 1737400.0,
            "JPL_DE440", "DE440", "NASA_PLANETARY_FACT_SHEET", "volumetric_mean", false};
}

inline CelestialBodySpec mars_system_de440() {
    return {"mars", "Mars System", 4.2828375816e13, 3396200.0,
            "JPL_DE440", "DE440", "NASA_PLANETARY_FACT_SHEET", "equatorial", true};
}

inline CelestialBodySpec jupiter_system_de440() {
    return {"jupiter", "Jupiter System", 1.267127641e17, 71492000.0,
            "JPL_DE440", "DE440", "NASA_PLANETARY_FACT_SHEET", "equatorial_1bar", true};
}

inline CelestialBodySpec custom_body(std::string id, std::string name,
                                     double mu_m3_s2, double min_radius_m) {
    CelestialBodySpec spec{std::move(id), std::move(name), mu_m3_s2, min_radius_m,
                           "custom", "custom_v1", "custom", "custom_v1", false};
    spec.validate();
    return spec;
}

} // namespace warpcad::environment
