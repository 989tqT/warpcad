#pragma once

#include "core/math/vec3.hpp"
#include "core/time/time_scales.hpp"
#include "physics/dynamics/orbital_elements.hpp"

#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>

namespace warpcad::environment {

// provenance metadata for offline ephemeris sources
// native_time_scale describes the original dataset scale (not the tdb query contract)
struct EphemerisProvenance {
    std::string source{};
    std::string version{};
    std::string checksum_sha256{};
    std::string reference_frame = "F_I";
    time::TimeScale native_time_scale = time::TimeScale::Tdb;
    std::string units = "m, m/s";
    bool is_real_world_epoch = false;

    void validate() const {
        if (source.empty() || version.empty()) {
            throw std::domain_error("ephemeris source and version must not be empty");
        }
        if (reference_frame != "F_I") {
            throw std::domain_error("ephemeris reference_frame must be F_I");
        }
        if (units != "m, m/s") {
            throw std::domain_error("ephemeris units must be 'm, m/s'");
        }
        // validate native_time_scale enum value
        (void)time::time_scale_name(native_time_scale);
    }
};

struct BodyEphemerisState {
    bool ok = false;
    math::Vec3 position_i_m{};
    math::Vec3 velocity_i_m_s{};
    std::string error{};
};

// offline read-only ephemeris provider interface: always queried with tdb epoch
class IEphemerisProvider {
public:
    virtual ~IEphemerisProvider() = default;
    virtual const EphemerisProvenance& provenance() const = 0;
    virtual BodyEphemerisState query(std::string_view body_id, const time::TdbEpoch& epoch_tdb) const = 0;
};

// static fixed-position body provider (custom mode / static multi-body tests)
class StaticEphemerisProvider final : public IEphemerisProvider {
public:
    struct Entry {
        math::Vec3 position_i_m{};
        math::Vec3 velocity_i_m_s{};
    };

    StaticEphemerisProvider(EphemerisProvenance prov,
                            std::map<std::string, Entry, std::less<>> entries)
        : provenance_(std::move(prov)), entries_(std::move(entries)) {
        provenance_.validate();
        for (const auto& [id, e] : entries_) {
            if (id.empty() || !e.position_i_m.is_finite() || !e.velocity_i_m_s.is_finite()) {
                throw std::domain_error("invalid static ephemeris entry");
            }
        }
    }

    const EphemerisProvenance& provenance() const override { return provenance_; }

    BodyEphemerisState query(std::string_view body_id, const time::TdbEpoch& epoch_tdb) const override {
        if (!std::isfinite(epoch_tdb.raw.seconds_of_day)) {
            return {false, {}, {}, "non-finite query epoch"};
        }
        const auto it = entries_.find(body_id);
        if (it == entries_.end()) {
            return {false, {}, {}, "unknown body_id in static ephemeris"};
        }
        return {true, it->second.position_i_m, it->second.velocity_i_m_s, {}};
    }

private:
    EphemerisProvenance provenance_{};
    std::map<std::string, Entry, std::less<>> entries_{};
};

// analytical elliptical keplerian provider relative to origin in f_i (offline, deterministic)
class KeplerEphemerisProvider final : public IEphemerisProvider {
public:
    struct OrbitEntry {
        double mu_central_m3_s2 = 0.0;
        double semi_major_axis_m = 0.0;
        double eccentricity = 0.0;
        double inclination_rad = 0.0;
        double raan_rad = 0.0;
        double arg_perigee_rad = 0.0;
        double mean_anomaly_at_epoch_rad = 0.0;
        time::TdbEpoch epoch_tdb{};
    };

    KeplerEphemerisProvider(EphemerisProvenance prov,
                            std::map<std::string, OrbitEntry, std::less<>> orbits,
                            double max_abs_dt_days = 36525.0)
        : provenance_(std::move(prov)), orbits_(std::move(orbits)), max_abs_dt_days_(max_abs_dt_days) {
        provenance_.validate();
        if (!std::isfinite(max_abs_dt_days_) || max_abs_dt_days_ <= 0.0) {
            throw std::domain_error("max_abs_dt_days must be finite and positive");
        }
        for (const auto& [id, o] : orbits_) {
            if (id.empty() || !std::isfinite(o.mu_central_m3_s2) || o.mu_central_m3_s2 <= 0.0 ||
                !std::isfinite(o.semi_major_axis_m) || o.semi_major_axis_m <= 0.0 ||
                !std::isfinite(o.eccentricity) || o.eccentricity < 0.0 || o.eccentricity >= 1.0 ||
                !std::isfinite(o.inclination_rad) || !std::isfinite(o.raan_rad) ||
                !std::isfinite(o.arg_perigee_rad) || !std::isfinite(o.mean_anomaly_at_epoch_rad) ||
                !std::isfinite(o.epoch_tdb.raw.seconds_of_day)) {
                throw std::domain_error("invalid keplerian ephemeris entry");
            }
        }
    }

    const EphemerisProvenance& provenance() const override { return provenance_; }

    BodyEphemerisState query(std::string_view body_id, const time::TdbEpoch& epoch_tdb) const override {
        if (!std::isfinite(epoch_tdb.raw.seconds_of_day)) {
            return {false, {}, {}, "non-finite query epoch"};
        }
        const auto it = orbits_.find(body_id);
        if (it == orbits_.end()) {
            return {false, {}, {}, "unknown body_id in kepler ephemeris"};
        }
        const auto& o = it->second;
        const double dt_s = time::SplitEpoch::diff_seconds(epoch_tdb.raw, o.epoch_tdb.raw);
        if (!std::isfinite(dt_s) || std::abs(dt_s) > max_abs_dt_days_ * time::kSecondsPerDay) {
            return {false, {}, {}, "query epoch outside kepler ephemeris coverage window"};
        }

        const double a = o.semi_major_axis_m;
        const double n = std::sqrt(o.mu_central_m3_s2 / (a * a * a));
        const double mean_anom = physics::wrap_two_pi(o.mean_anomaly_at_epoch_rad + n * dt_s);

        // newton solve m = e_anom - e * sin(e_anom)
        double e_anom = (o.eccentricity > 0.8) ? units::kPi : mean_anom;
        bool converged = false;
        for (int iter = 0; iter < 64; ++iter) {
            const double f = e_anom - o.eccentricity * std::sin(e_anom) - mean_anom;
            const double fp = 1.0 - o.eccentricity * std::cos(e_anom);
            const double step = f / fp;
            e_anom -= step;
            if (std::abs(step) <= 1e-14) {
                converged = true;
                break;
            }
        }
        if (!converged || !std::isfinite(e_anom)) {
            return {false, {}, {}, "kepler equation solver failed to converge"};
        }

        const double nu = 2.0 * std::atan2(
            std::sqrt(1.0 + o.eccentricity) * std::sin(0.5 * e_anom),
            std::sqrt(1.0 - o.eccentricity) * std::cos(0.5 * e_anom));
        const auto pair = physics::elements_to_state(
            a, o.eccentricity, o.inclination_rad, o.raan_rad, o.arg_perigee_rad, nu, o.mu_central_m3_s2);
        if (!pair.position_m.is_finite() || !pair.velocity_m_s.is_finite()) {
            return {false, {}, {}, "kepler ephemeris state non-finite"};
        }
        return {true, pair.position_m, pair.velocity_m_s, {}};
    }

private:
    EphemerisProvenance provenance_{};
    std::map<std::string, OrbitEntry, std::less<>> orbits_{};
    double max_abs_dt_days_ = 36525.0;
};

} // namespace warpcad::environment
