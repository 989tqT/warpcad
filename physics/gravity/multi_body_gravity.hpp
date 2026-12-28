#pragma once

#include "core/math/vec3.hpp"
#include "environment/celestial_body.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace warpcad::physics {

struct ActiveBodyState {
    environment::CelestialBodySpec spec{};
    math::Vec3 position_i_m{};
};

enum class MultiBodyGravityStatus {
    Ok,
    ImpactOrSingularity,
    NumericalError,
    InvalidInput,
};

struct MultiBodyGravityResult {
    bool ok = false;
    MultiBodyGravityStatus status = MultiBodyGravityStatus::InvalidInput;
    math::Vec3 acceleration_m_s2{};
    std::string impact_body_id{};
    std::string error{};
};

struct MultiBodyPotentialResult {
    bool ok = false;
    MultiBodyGravityStatus status = MultiBodyGravityStatus::InvalidInput;
    double potential_j_kg = 0.0;
    std::string impact_body_id{};
    std::string error{};
};

struct BattinFResult {
    bool ok = false;
    double value = 0.0;
};

namespace detail {

// overflow-safe euclidean norm
inline double safe_norm(const math::Vec3& v) {
    return std::hypot(v.x, v.y, v.z);
}

// exponent-balanced computation of (mu * scale) / r^2 using frexp/ldexp
// preserves representable normal/subnormal results and fails closed on overflow or true underflow
inline bool safe_scaled_mu_over_r2(double mu, double scale, double r, double& out_mag) {
    if (!std::isfinite(mu) || mu <= 0.0 || !std::isfinite(scale) || scale <= 0.0 ||
        !std::isfinite(r) || r <= 0.0) {
        return false;
    }
    int e_mu = 0;
    int e_s = 0;
    int e_r = 0;
    const double m_mu = std::frexp(mu, &e_mu);
    const double m_s = std::frexp(scale, &e_s);
    const double m_r = std::frexp(r, &e_r);
    const double m_res = (m_mu * m_s) / (m_r * m_r);
    const int e_res = e_mu + e_s - 2 * e_r;
    const double mag = std::ldexp(m_res, e_res);
    if (!std::isfinite(mag) || mag <= 0.0) {
        return false;
    }
    out_mag = mag;
    return true;
}

inline MultiBodyGravityStatus validate_body_list(const std::vector<ActiveBodyState>& bodies,
                                                 std::string& error_out) {
    std::set<std::string, std::less<>> seen_ids;
    for (const auto& body : bodies) {
        try {
            body.spec.validate();
        } catch (const std::domain_error& ex) {
            error_out = ex.what();
            return MultiBodyGravityStatus::InvalidInput;
        }
        if (!body.position_i_m.is_finite()) {
            error_out = "non-finite body position for id: " + body.spec.id;
            return MultiBodyGravityStatus::NumericalError;
        }
        const auto [it, inserted] = seen_ids.emplace(body.spec.id);
        (void)it;
        if (!inserted) {
            error_out = "duplicate body id: " + body.spec.id;
            return MultiBodyGravityStatus::InvalidInput;
        }
    }
    return MultiBodyGravityStatus::Ok;
}

// deterministic collision selection: deepest penetration margin first, then lexicographical id
inline void record_impact_candidate(bool& has_impact,
                                    double& worst_margin,
                                    std::string& impact_id,
                                    double dist_m,
                                    double min_radius_m,
                                    std::string_view body_id) {
    const double margin = dist_m - min_radius_m;
    if (!has_impact || margin < worst_margin ||
        (margin == worst_margin && body_id < impact_id)) {
        has_impact = true;
        worst_margin = margin;
        impact_id.assign(body_id);
    }
}

} // namespace detail

// cancellation-free battin f(q) = q * (3 + 3q + q^2) / (1 + (1 + q)^(3/2))
// caller must ensure 1 + q > 0
inline BattinFResult battin_f(double q) {
    if (!std::isfinite(q)) {
        return {false, 0.0};
    }
    const double one_plus_q = 1.0 + q;
    if (!std::isfinite(one_plus_q) || one_plus_q <= 0.0) {
        return {false, 0.0};
    }
    const double num = q * (3.0 + q * (3.0 + q));
    const double denom = 1.0 + one_plus_q * std::sqrt(one_plus_q);
    if (!std::isfinite(num) || !std::isfinite(denom) || denom <= 0.0) {
        return {false, 0.0};
    }
    const double val = num / denom;
    if (!std::isfinite(val)) {
        return {false, 0.0};
    }
    return {true, val};
}

// evaluate single third-body tidal perturbation relative to central body using battin f(q)
// a_3b = -mu_j / ||r_cj - r_sc||^3 * (r_sc + f(q) * r_cj)
inline MultiBodyGravityResult third_body_perturbation_battin(const math::Vec3& r_sc_m,
                                                             const math::Vec3& r_cj_m,
                                                             const environment::CelestialBodySpec& body_j) {
    try {
        body_j.validate();
    } catch (const std::domain_error& ex) {
        return {false, MultiBodyGravityStatus::InvalidInput, {}, {}, ex.what()};
    }
    if (!r_sc_m.is_finite() || !r_cj_m.is_finite()) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {}, "non-finite position vector"};
    }
    if (body_j.mu_m3_s2 == 0.0) {
        return {true, MultiBodyGravityStatus::Ok, {0.0, 0.0, 0.0}, {}, {}};
    }

    const double r_cj_norm = detail::safe_norm(r_cj_m);
    if (!std::isfinite(r_cj_norm) || r_cj_norm <= 0.0) {
        return {false, MultiBodyGravityStatus::InvalidInput, {}, {},
                "zero or non-finite central-to-perturbing body separation for id: " + body_j.id};
    }

    const math::Vec3 d_sc_to_j = r_cj_m - r_sc_m;
    if (!d_sc_to_j.is_finite()) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {}, "non-finite relative displacement"};
    }
    const double dist_j = detail::safe_norm(d_sc_to_j);
    if (!std::isfinite(dist_j)) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {}, "non-finite distance to body"};
    }
    if (dist_j <= body_j.min_radius_m) {
        return {false, MultiBodyGravityStatus::ImpactOrSingularity, {}, body_j.id,
                "impact or singularity with body: " + body_j.id};
    }
    // tidal perturbation is zero iff r_sc == 0 (v -> v/||v||^3 is injective on r^3 \ {0})
    if (r_sc_m.x == 0.0 && r_sc_m.y == 0.0 && r_sc_m.z == 0.0) {
        return {true, MultiBodyGravityStatus::Ok, {0.0, 0.0, 0.0}, {}, {}};
    }

    // unit-scale vectors before computing q to prevent ||r_cj||^2 overflow
    const math::Vec3 u_cj = r_cj_m / r_cj_norm;
    const math::Vec3 s_sc = r_sc_m / r_cj_norm;
    const double q = s_sc.dot(s_sc - u_cj * 2.0);
    const BattinFResult fq = battin_f(q);
    if (!fq.ok) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                "invalid battin f(q) domain for body: " + body_j.id};
    }

    // normalize bracket_hat before exponent-balanced scaling to avoid premature mag underflow
    const math::Vec3 bracket_hat = r_sc_m / dist_j + (r_cj_m / dist_j) * fq.value;
    if (!bracket_hat.is_finite()) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                "non-finite battin bracket vector for body: " + body_j.id};
    }
    const double b_norm = detail::safe_norm(bracket_hat);
    if (!std::isfinite(b_norm)) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                "non-finite battin bracket norm for body: " + body_j.id};
    }
    if (b_norm == 0.0) {
        // r_sc != 0 here, so zero bracket norm indicates numerical underflow
        return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                "battin bracket underflowed to zero for nonzero r_sc on body: " + body_j.id};
    }

    double mag = 0.0;
    if (!detail::safe_scaled_mu_over_r2(body_j.mu_m3_s2, b_norm, dist_j, mag)) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                "battin acceleration overflow or unrepresentable underflow for body: " + body_j.id};
    }

    const math::Vec3 accel = (bracket_hat / b_norm) * (-mag);
    if (!accel.is_finite()) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                "non-finite battin acceleration for body: " + body_j.id};
    }
    return {true, MultiBodyGravityStatus::Ok, accel, {}, {}};
}

// direct barycentric multi-body gravity in global f_i:
// a(r) = -sum_j (mu_j / ||d_j||^2) * (d_j / ||d_j||)
inline MultiBodyGravityResult direct_barycentric_gravity(const math::Vec3& r_i_m,
                                                         const std::vector<ActiveBodyState>& bodies) {
    if (!r_i_m.is_finite()) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {}, "non-finite spacecraft position"};
    }
    std::string err;
    const auto val_status = detail::validate_body_list(bodies, err);
    if (val_status != MultiBodyGravityStatus::Ok) {
        return {false, val_status, {}, {}, err};
    }

    bool has_impact = false;
    double worst_margin = 0.0;
    std::string impact_id;
    math::Vec3 total_a{0.0, 0.0, 0.0};

    for (const auto& body : bodies) {
        if (body.spec.mu_m3_s2 == 0.0) {
            continue;
        }
        const math::Vec3 d = r_i_m - body.position_i_m;
        if (!d.is_finite()) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                    "non-finite displacement for body: " + body.spec.id};
        }
        const double dist = detail::safe_norm(d);
        if (!std::isfinite(dist)) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                    "non-finite distance for body: " + body.spec.id};
        }
        if (dist <= body.spec.min_radius_m) {
            detail::record_impact_candidate(has_impact, worst_margin, impact_id,
                                            dist, body.spec.min_radius_m, body.spec.id);
            continue;
        }
        if (has_impact) {
            continue;
        }

        double mag = 0.0;
        if (!detail::safe_scaled_mu_over_r2(body.spec.mu_m3_s2, 1.0, dist, mag)) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                    "gravitational acceleration overflow or unrepresentable underflow for body: " +
                        body.spec.id};
        }
        total_a += (d / dist) * (-mag);
        if (!total_a.is_finite()) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                    "non-finite summed gravitational acceleration"};
        }
    }

    if (has_impact) {
        return {false, MultiBodyGravityStatus::ImpactOrSingularity, {}, impact_id,
                "impact or singularity with body: " + impact_id};
    }
    return {true, MultiBodyGravityStatus::Ok, total_a, {}, {}};
}

// central-body relative multi-body gravity using battin f(q) for all j != c
// r_sc_m is spacecraft position relative to central body c (r_sc = r_i - r_c)
inline MultiBodyGravityResult central_body_relative_gravity_battin(
    const math::Vec3& r_sc_m,
    std::string_view central_body_id,
    const std::vector<ActiveBodyState>& bodies) {
    if (!r_sc_m.is_finite()) {
        return {false, MultiBodyGravityStatus::NumericalError, {}, {}, "non-finite relative spacecraft position"};
    }
    if (central_body_id.empty()) {
        return {false, MultiBodyGravityStatus::InvalidInput, {}, {}, "central_body_id must not be empty"};
    }
    std::string err;
    const auto val_status = detail::validate_body_list(bodies, err);
    if (val_status != MultiBodyGravityStatus::Ok) {
        return {false, val_status, {}, {}, err};
    }

    std::size_t central_idx = bodies.size();
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        if (bodies[i].spec.id == central_body_id) {
            central_idx = i;
            break;
        }
    }
    if (central_idx == bodies.size()) {
        return {false, MultiBodyGravityStatus::InvalidInput, {}, {},
                "central_body_id not found in active bodies"};
    }

    const auto& central = bodies[central_idx];
    bool has_impact = false;
    double worst_margin = 0.0;
    std::string impact_id;
    math::Vec3 total_a{0.0, 0.0, 0.0};

    // check central body first, then continue checking all bodies for deterministic impact selection
    if (central.spec.mu_m3_s2 > 0.0) {
        const double dist_c = detail::safe_norm(r_sc_m);
        if (!std::isfinite(dist_c)) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {}, "non-finite distance to central body"};
        }
        if (dist_c <= central.spec.min_radius_m) {
            detail::record_impact_candidate(has_impact, worst_margin, impact_id,
                                            dist_c, central.spec.min_radius_m, central.spec.id);
        } else {
            double mag_c = 0.0;
            if (!detail::safe_scaled_mu_over_r2(central.spec.mu_m3_s2, 1.0, dist_c, mag_c)) {
                return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                        "central body acceleration overflow or unrepresentable underflow"};
            }
            total_a = (r_sc_m / dist_c) * (-mag_c);
            if (!total_a.is_finite()) {
                return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                        "non-finite central body acceleration"};
            }
        }
    }

    for (std::size_t i = 0; i < bodies.size(); ++i) {
        if (i == central_idx || bodies[i].spec.mu_m3_s2 == 0.0) {
            continue;
        }
        const auto& body = bodies[i];
        const math::Vec3 r_cj = body.position_i_m - central.position_i_m;
        if (!r_cj.is_finite()) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                    "non-finite central-to-body displacement for id: " + body.spec.id};
        }
        const double r_cj_norm = detail::safe_norm(r_cj);
        if (!std::isfinite(r_cj_norm) || r_cj_norm <= 0.0) {
            return {false, MultiBodyGravityStatus::InvalidInput, {}, {},
                    "coincident perturbing body with central body: " + body.spec.id};
        }
        const math::Vec3 d_sc_to_j = r_cj - r_sc_m;
        if (!d_sc_to_j.is_finite()) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                    "non-finite relative displacement for body: " + body.spec.id};
        }
        const double dist_j = detail::safe_norm(d_sc_to_j);
        if (!std::isfinite(dist_j)) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                    "non-finite distance for body: " + body.spec.id};
        }
        if (dist_j <= body.spec.min_radius_m) {
            detail::record_impact_candidate(has_impact, worst_margin, impact_id,
                                            dist_j, body.spec.min_radius_m, body.spec.id);
            continue;
        }
        if (has_impact) {
            continue;
        }

        const auto pert = third_body_perturbation_battin(r_sc_m, r_cj, body.spec);
        if (!pert.ok) {
            return pert;
        }
        total_a += pert.acceleration_m_s2;
        if (!total_a.is_finite()) {
            return {false, MultiBodyGravityStatus::NumericalError, {}, {},
                    "non-finite summed relative gravitational acceleration"};
        }
    }

    if (has_impact) {
        return {false, MultiBodyGravityStatus::ImpactOrSingularity, {}, impact_id,
                "impact or singularity with body: " + impact_id};
    }
    return {true, MultiBodyGravityStatus::Ok, total_a, {}, {}};
}

// gravitational specific potential phi(r) = -sum_j mu_j / ||r - r_j||
inline MultiBodyPotentialResult multi_body_potential(const math::Vec3& r_i_m,
                                                     const std::vector<ActiveBodyState>& bodies) {
    if (!r_i_m.is_finite()) {
        return {false, MultiBodyGravityStatus::NumericalError, 0.0, {}, "non-finite spacecraft position"};
    }
    std::string err;
    const auto val_status = detail::validate_body_list(bodies, err);
    if (val_status != MultiBodyGravityStatus::Ok) {
        return {false, val_status, 0.0, {}, err};
    }

    bool has_impact = false;
    double worst_margin = 0.0;
    std::string impact_id;
    double phi = 0.0;

    for (const auto& body : bodies) {
        if (body.spec.mu_m3_s2 == 0.0) {
            continue;
        }
        const math::Vec3 d = r_i_m - body.position_i_m;
        if (!d.is_finite()) {
            return {false, MultiBodyGravityStatus::NumericalError, 0.0, {},
                    "non-finite displacement for body: " + body.spec.id};
        }
        const double dist = detail::safe_norm(d);
        if (!std::isfinite(dist)) {
            return {false, MultiBodyGravityStatus::NumericalError, 0.0, {},
                    "non-finite distance for body: " + body.spec.id};
        }
        if (dist <= body.spec.min_radius_m) {
            detail::record_impact_candidate(has_impact, worst_margin, impact_id,
                                            dist, body.spec.min_radius_m, body.spec.id);
            continue;
        }
        if (has_impact) {
            continue;
        }
        phi += -body.spec.mu_m3_s2 / dist;
        if (!std::isfinite(phi)) {
            return {false, MultiBodyGravityStatus::NumericalError, 0.0, {},
                    "non-finite gravitational potential"};
        }
    }

    if (has_impact) {
        return {false, MultiBodyGravityStatus::ImpactOrSingularity, 0.0, impact_id,
                "impact or singularity with body: " + impact_id};
    }
    return {true, MultiBodyGravityStatus::Ok, phi, {}, {}};
}

} // namespace warpcad::physics
