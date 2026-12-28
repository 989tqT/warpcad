#pragma once

#include "core/math/vec3.hpp"
#include "environment/celestial_body.hpp"
#include "physics/dynamics/translational_state.hpp"
#include "physics/gravity/multi_body_gravity.hpp"
#include "physics/integrators/rk45.hpp"
#include "simulation/simulation_state.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace warpcad::simulation {

struct ClosedBodyInitialState {
    environment::CelestialBodySpec spec{};
    math::Vec3 position_i_m{};
    math::Vec3 velocity_i_m_s{};
};

struct ClosedBodySnapshot {
    environment::CelestialBodySpec spec{};
    double mass_kg = 0.0;
    math::Vec3 position_i_m{};
    math::Vec3 velocity_i_m_s{};
    math::Vec3 acceleration_i_m_s2{};
};

struct ClosedSpacecraftConfig {
    bool enabled = false;
    double mass_kg = 0.0;        // 0 = passive test particle; > 0 = mutual back-reaction via g * mass
    double min_radius_m = 0.0;
    math::Vec3 position_i_m{};
    math::Vec3 velocity_i_m_s{};
};

struct ClosedNBodyConfig {
    // codata 2018 newtonian constant of gravitation (m^3 / (kg * s^2))
    double g_m3_kg_s2 = 6.67430e-11;
    std::vector<ClosedBodyInitialState> bodies{};
    ClosedSpacecraftConfig spacecraft{};
    physics::Rk45Config rk45{};
};

struct ClosedNBodySnapshot {
    SimStatus status = SimStatus::Ready;
    double time_s = 0.0;
    std::vector<ClosedBodySnapshot> bodies{};
    bool has_spacecraft = false;
    double spacecraft_mass_kg = 0.0;
    math::Vec3 spacecraft_position_i_m{};
    math::Vec3 spacecraft_velocity_i_m_s{};
    math::Vec3 spacecraft_acceleration_i_m_s2{};
    math::Vec3 total_linear_momentum_kg_m_s{};
    math::Vec3 total_angular_momentum_kg_m2_s{};
    double total_mechanical_energy_j = 0.0;
    bool derived_telemetry_valid = false;
    physics::ConservationStatus conservation{};
    std::string impact_body_id{};
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
    std::string error{};
};

// owns and mutually integrates all participating celestial bodies plus optional spacecraft
// strictly separate from prescribed_multibody_runner (different ownership and invariants)
class ClosedNBodyRunner {
public:
    explicit ClosedNBodyRunner(ClosedNBodyConfig cfg) : cfg_(std::move(cfg)) {
        init();
    }

    ClosedNBodySnapshot snapshot() const { return snap_; }

    SimStatus run_rk4(double t_end_s, double dt_s) {
        if (snap_.status != SimStatus::Ready && snap_.status != SimStatus::Completed) {
            return snap_.status;
        }
        if (!std::isfinite(t_end_s) || t_end_s < t_s_ || !std::isfinite(dt_s) || dt_s <= 0.0) {
            snap_.status = SimStatus::InvalidConfig;
            snap_.error = "invalid t_end_s or dt_s for rk4";
            return snap_.status;
        }
        if (t_end_s == t_s_) {
            snap_.status = SimStatus::Completed;
            return snap_.status;
        }

        const std::size_t n = state_.size();
        std::vector<double> k1(n), k2(n), k3(n), k4(n), tmp(n), y_next(n);
        SimStatus fail_status = SimStatus::NumericalError;
        std::string impact_id;
        std::string err;

        while (t_s_ < t_end_s) {
            if (snap_.accepted_steps >= cfg_.rk45.max_total_steps) {
                return abort_run(SimStatus::MaxStepsExceeded, {}, "rk4 max total steps exceeded");
            }
            const double remaining = t_end_s - t_s_;
            const bool is_final = dt_s >= remaining;
            const double h = is_final ? remaining : dt_s;

            if (!eval_rhs(state_, k1, fail_status, impact_id, err)) {
                return abort_run(fail_status, impact_id, err);
            }
            for (std::size_t i = 0; i < n; ++i) tmp[i] = state_[i] + 0.5 * h * k1[i];
            if (!eval_rhs(tmp, k2, fail_status, impact_id, err)) {
                return abort_run(fail_status, impact_id, err);
            }
            for (std::size_t i = 0; i < n; ++i) tmp[i] = state_[i] + 0.5 * h * k2[i];
            if (!eval_rhs(tmp, k3, fail_status, impact_id, err)) {
                return abort_run(fail_status, impact_id, err);
            }
            for (std::size_t i = 0; i < n; ++i) tmp[i] = state_[i] + h * k3[i];
            if (!eval_rhs(tmp, k4, fail_status, impact_id, err)) {
                return abort_run(fail_status, impact_id, err);
            }
            for (std::size_t i = 0; i < n; ++i) {
                y_next[i] = state_[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
                if (!std::isfinite(y_next[i])) {
                    return abort_run(SimStatus::NumericalError, {}, "non-finite rk4 next state");
                }
            }
            state_.swap(y_next);
            t_s_ = is_final ? t_end_s : (t_s_ + h);
            ++snap_.accepted_steps;
        }

        if (!refresh_telemetry(SimStatus::Completed)) {
            return snap_.status;
        }
        return snap_.status;
    }

    SimStatus run_rk45(double t_end_s) {
        if (snap_.status != SimStatus::Ready && snap_.status != SimStatus::Completed) {
            return snap_.status;
        }
        if (!std::isfinite(t_end_s) || t_end_s < t_s_) {
            snap_.status = SimStatus::InvalidConfig;
            snap_.error = "t_end_s must be finite and >= current simulation time";
            return snap_.status;
        }
        if (t_end_s == t_s_) {
            snap_.status = SimStatus::Completed;
            return snap_.status;
        }

        constexpr double a21 = 1.0 / 5.0;
        constexpr double a31 = 3.0 / 40.0,       a32 = 9.0 / 40.0;
        constexpr double a41 = 44.0 / 45.0,      a42 = -56.0 / 15.0,      a43 = 32.0 / 9.0;
        constexpr double a51 = 19372.0 / 6561.0, a52 = -25360.0 / 2187.0, a53 = 64448.0 / 6561.0, a54 = -212.0 / 729.0;
        constexpr double a61 = 9017.0 / 3168.0,  a62 = -355.0 / 33.0,     a63 = 46732.0 / 5247.0, a64 = 49.0 / 176.0, a65 = -5103.0 / 18656.0;
        constexpr double b1 = 35.0 / 384.0, b3 = 500.0 / 1113.0, b4 = 125.0 / 192.0, b5 = -2187.0 / 6784.0, b6 = 11.0 / 84.0;
        constexpr double e1 = 71.0 / 57600.0, e3 = -71.0 / 16695.0, e4 = 71.0 / 1920.0,
                         e5 = -17253.0 / 339200.0, e6 = 22.0 / 525.0, e7 = -1.0 / 40.0;

        const std::size_t n = state_.size();
        std::vector<double> k1(n), k2(n), k3(n), k4(n), k5(n), k6(n), k7(n), st(n), y_next(n);
        SimStatus fail_status = SimStatus::NumericalError;
        std::string impact_id;
        std::string err;

        if (!eval_rhs(state_, k1, fail_status, impact_id, err)) {
            return abort_run(fail_status, impact_id, err);
        }

        double h = std::clamp(h_hint_s_, cfg_.rk45.h_min_s, cfg_.rk45.h_max_s);
        std::size_t consecutive_rejects = 0;
        bool prev_rejected = false;

        auto handle_stage_fail = [&](double step) -> bool {
            h = 0.5 * step;
            prev_rejected = true;
            ++snap_.rejected_steps;
            if (++consecutive_rejects > cfg_.rk45.max_rejected_per_step || h < cfg_.rk45.h_min_s) {
                (void)abort_run(fail_status, impact_id, err);
                return false;
            }
            return true;
        };

        while (t_s_ < t_end_s) {
            if (snap_.accepted_steps >= cfg_.rk45.max_total_steps) {
                return abort_run(SimStatus::MaxStepsExceeded, {}, "rk45 max total steps exceeded");
            }
            const double remaining = t_end_s - t_s_;
            const bool is_final = h >= remaining;
            const double step = is_final ? remaining : h;

            for (std::size_t i = 0; i < n; ++i) st[i] = state_[i] + step * (a21 * k1[i]);
            if (!eval_rhs(st, k2, fail_status, impact_id, err)) { if (!handle_stage_fail(step)) return snap_.status; continue; }

            for (std::size_t i = 0; i < n; ++i) st[i] = state_[i] + step * (a31 * k1[i] + a32 * k2[i]);
            if (!eval_rhs(st, k3, fail_status, impact_id, err)) { if (!handle_stage_fail(step)) return snap_.status; continue; }

            for (std::size_t i = 0; i < n; ++i) st[i] = state_[i] + step * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
            if (!eval_rhs(st, k4, fail_status, impact_id, err)) { if (!handle_stage_fail(step)) return snap_.status; continue; }

            for (std::size_t i = 0; i < n; ++i) st[i] = state_[i] + step * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
            if (!eval_rhs(st, k5, fail_status, impact_id, err)) { if (!handle_stage_fail(step)) return snap_.status; continue; }

            for (std::size_t i = 0; i < n; ++i) st[i] = state_[i] + step * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
            if (!eval_rhs(st, k6, fail_status, impact_id, err)) { if (!handle_stage_fail(step)) return snap_.status; continue; }

            for (std::size_t i = 0; i < n; ++i) {
                y_next[i] = state_[i] + step * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] + b6 * k6[i]);
            }
            if (!eval_rhs(y_next, k7, fail_status, impact_id, err)) { if (!handle_stage_fail(step)) return snap_.status; continue; }

            double err_sq_sum = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                const bool is_pos = (i % 6) < 3;
                const double atol = is_pos ? cfg_.rk45.atol_pos_m : cfg_.rk45.atol_vel_m_s;
                const double scale = atol + cfg_.rk45.rtol * std::max(std::abs(state_[i]), std::abs(y_next[i]));
                const double err_i = step * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
                const double ratio = err_i / scale;
                err_sq_sum += ratio * ratio;
            }
            const double err_norm = std::sqrt(err_sq_sum / static_cast<double>(n));
            if (!std::isfinite(err_norm)) {
                return abort_run(SimStatus::NumericalError, {}, "non-finite rk45 error norm");
            }

            if (err_norm <= 1.0) {
                t_s_ = is_final ? t_end_s : (t_s_ + step);
                state_.swap(y_next);
                k1.swap(k7);
                ++snap_.accepted_steps;
                consecutive_rejects = 0;
                const double fac_raw = (err_norm == 0.0) ? 5.0 : (0.9 * std::pow(err_norm, -0.2));
                const double max_fac = prev_rejected ? 1.0 : 5.0;
                const double fac = std::clamp(fac_raw, 0.2, max_fac);
                if (!is_final) {
                    h = std::clamp(step * fac, cfg_.rk45.h_min_s, cfg_.rk45.h_max_s);
                }
                prev_rejected = false;
            } else {
                const double fac = std::clamp(0.9 * std::pow(err_norm, -0.2), 0.1, 0.8);
                const double new_h = step * fac;
                prev_rejected = true;
                ++snap_.rejected_steps;
                if (++consecutive_rejects > cfg_.rk45.max_rejected_per_step || new_h < cfg_.rk45.h_min_s) {
                    return abort_run(SimStatus::StepSizeUnderflow, {}, "rk45 step size underflow");
                }
                h = new_h;
            }
        }

        h_hint_s_ = h;
        if (!refresh_telemetry(SimStatus::Completed)) {
            return snap_.status;
        }
        return snap_.status;
    }

private:
    struct InternalBody {
        environment::CelestialBodySpec spec{};
        double mass_kg = 0.0;
    };

    ClosedNBodyConfig cfg_{};
    std::vector<InternalBody> bodies_{};
    std::vector<double> state_{}; // [r_0, v_0, ..., r_{N-1}, v_{N-1}, (r_sc, v_sc)]
    double t_s_ = 0.0;
    double h_hint_s_ = 1.0;
    ClosedNBodySnapshot snap_{};

    std::size_t body_count() const { return bodies_.size(); }
    bool has_sc() const { return cfg_.spacecraft.enabled; }
    std::size_t sc_offset() const { return 6 * bodies_.size(); }

    static math::Vec3 get_pos(const std::vector<double>& y, std::size_t base) {
        return {y[base], y[base + 1], y[base + 2]};
    }
    static math::Vec3 get_vel(const std::vector<double>& y, std::size_t base) {
        return {y[base + 3], y[base + 4], y[base + 5]};
    }
    static void set_pos(std::vector<double>& y, std::size_t base, const math::Vec3& v) {
        y[base] = v.x; y[base + 1] = v.y; y[base + 2] = v.z;
    }
    static void set_vel(std::vector<double>& y, std::size_t base, const math::Vec3& v) {
        y[base + 3] = v.x; y[base + 4] = v.y; y[base + 5] = v.z;
    }

    void clear_derived_telemetry() {
        for (auto& b : snap_.bodies) {
            b.acceleration_i_m_s2 = {};
        }
        snap_.spacecraft_acceleration_i_m_s2 = {};
        snap_.total_linear_momentum_kg_m_s = {};
        snap_.total_angular_momentum_kg_m2_s = {};
        snap_.total_mechanical_energy_j = 0.0;
        snap_.derived_telemetry_valid = false;
    }

    SimStatus abort_run(SimStatus st, const std::string& impact_id, const std::string& err) {
        // sync last accepted positions, velocities, time, and recompute derived telemetry non-recursively
        const std::size_t n_b = body_count();
        const std::size_t expected = 6 * (n_b + (has_sc() ? 1 : 0));
        if (state_.size() == expected && n_b > 0) {
            snap_.time_s = t_s_;
            snap_.bodies.resize(n_b);
            for (std::size_t i = 0; i < n_b; ++i) {
                snap_.bodies[i].spec = bodies_[i].spec;
                snap_.bodies[i].mass_kg = bodies_[i].mass_kg;
                snap_.bodies[i].position_i_m = get_pos(state_, 6 * i);
                snap_.bodies[i].velocity_i_m_s = get_vel(state_, 6 * i);
                snap_.bodies[i].acceleration_i_m_s2 = {};
            }
            if (has_sc()) {
                snap_.has_spacecraft = true;
                snap_.spacecraft_mass_kg = cfg_.spacecraft.mass_kg;
                snap_.spacecraft_position_i_m = get_pos(state_, sc_offset());
                snap_.spacecraft_velocity_i_m_s = get_vel(state_, sc_offset());
                snap_.spacecraft_acceleration_i_m_s2 = {};
            } else {
                snap_.has_spacecraft = false;
            }

            ClosedNBodySnapshot derived{};
            SimStatus d_fail = SimStatus::NumericalError;
            std::string d_impact;
            std::string d_err;
            if (try_compute_derived_telemetry(derived, d_fail, d_impact, d_err)) {
                snap_.bodies = std::move(derived.bodies);
                snap_.has_spacecraft = derived.has_spacecraft;
                snap_.spacecraft_mass_kg = derived.spacecraft_mass_kg;
                snap_.spacecraft_position_i_m = derived.spacecraft_position_i_m;
                snap_.spacecraft_velocity_i_m_s = derived.spacecraft_velocity_i_m_s;
                snap_.spacecraft_acceleration_i_m_s2 = derived.spacecraft_acceleration_i_m_s2;
                snap_.total_linear_momentum_kg_m_s = derived.total_linear_momentum_kg_m_s;
                snap_.total_angular_momentum_kg_m2_s = derived.total_angular_momentum_kg_m2_s;
                snap_.total_mechanical_energy_j = derived.total_mechanical_energy_j;
                snap_.derived_telemetry_valid = true;
            } else {
                clear_derived_telemetry();
            }
        } else {
            clear_derived_telemetry();
        }
        snap_.status = st;
        snap_.impact_body_id = (st == SimStatus::ImpactOrSingularity) ? impact_id : std::string{};
        snap_.error = err;
        return st;
    }

    void init() {
        snap_.status = SimStatus::InvalidConfig;
        if (!std::isfinite(cfg_.g_m3_kg_s2) || cfg_.g_m3_kg_s2 <= 0.0) {
            snap_.error = "g_m3_kg_s2 must be finite and positive";
            return;
        }
        if (!cfg_.rk45.is_valid()) {
            snap_.error = "invalid rk45 config";
            return;
        }
        if (cfg_.bodies.empty()) {
            snap_.error = "closed n-body system requires at least one celestial body";
            return;
        }
        if (cfg_.spacecraft.enabled) {
            if (!std::isfinite(cfg_.spacecraft.mass_kg) || cfg_.spacecraft.mass_kg < 0.0 ||
                !std::isfinite(cfg_.spacecraft.min_radius_m) || cfg_.spacecraft.min_radius_m < 0.0) {
                snap_.error = "invalid spacecraft mass or radius";
                return;
            }
            if (!cfg_.spacecraft.position_i_m.is_finite() || !cfg_.spacecraft.velocity_i_m_s.is_finite()) {
                snap_.status = SimStatus::NumericalError;
                snap_.error = "non-finite spacecraft initial state";
                return;
            }
        }

        // validate all bodies, check duplicate ids, then sort lexicographically for determinism
        std::set<std::string, std::less<>> seen_ids;
        std::vector<ClosedBodyInitialState> sorted_bodies = cfg_.bodies;
        for (const auto& b : sorted_bodies) {
            try {
                b.spec.validate();
            } catch (const std::domain_error& ex) {
                snap_.error = ex.what();
                return;
            }
            if (!b.position_i_m.is_finite() || !b.velocity_i_m_s.is_finite()) {
                snap_.status = SimStatus::NumericalError;
                snap_.error = "non-finite body initial state for id: " + b.spec.id;
                return;
            }
            if (!seen_ids.insert(b.spec.id).second) {
                snap_.error = "duplicate body id: " + b.spec.id;
                return;
            }
        }
        std::sort(sorted_bodies.begin(), sorted_bodies.end(),
                  [](const ClosedBodyInitialState& a, const ClosedBodyInitialState& b) {
                      return a.spec.id < b.spec.id;
                  });

        const std::size_t n_b = sorted_bodies.size();
        bodies_.reserve(n_b);
        state_.assign(6 * (n_b + (has_sc() ? 1 : 0)), 0.0);

        for (std::size_t i = 0; i < n_b; ++i) {
            const double mass_kg = sorted_bodies[i].spec.mu_m3_s2 / cfg_.g_m3_kg_s2;
            if (!std::isfinite(mass_kg) || mass_kg < 0.0) {
                snap_.status = SimStatus::NumericalError;
                snap_.error = "non-finite derived body mass for id: " + sorted_bodies[i].spec.id;
                return;
            }
            bodies_.push_back({sorted_bodies[i].spec, mass_kg});
            set_pos(state_, 6 * i, sorted_bodies[i].position_i_m);
            set_vel(state_, 6 * i, sorted_bodies[i].velocity_i_m_s);
        }
        if (has_sc()) {
            set_pos(state_, sc_offset(), cfg_.spacecraft.position_i_m);
            set_vel(state_, sc_offset(), cfg_.spacecraft.velocity_i_m_s);
        }

        // closed mutual n-body conserves total p, l, e simultaneously
        snap_.conservation.linear_momentum = physics::ConservationTag::ConservedCheck;
        snap_.conservation.angular_momentum = physics::ConservationTag::ConservedCheck;
        snap_.conservation.total_mechanical_energy = physics::ConservationTag::ConservedCheck;
        snap_.conservation.orbital_specific_energy = physics::ConservationTag::DiagnosticOnly;

        t_s_ = 0.0;
        h_hint_s_ = cfg_.rk45.h_initial_s;
        (void)refresh_telemetry(SimStatus::Ready);
    }

    bool eval_rhs(const std::vector<double>& y,
                  std::vector<double>& dydt,
                  SimStatus& fail_status,
                  std::string& impact_id_out,
                  std::string& error_out) const {
        const std::size_t n_b = body_count();
        const std::size_t total_entities = n_b + (has_sc() ? 1 : 0);

        for (double v : y) {
            if (!std::isfinite(v)) {
                fail_status = SimStatus::NumericalError;
                error_out = "non-finite state component in closed n-body system";
                return false;
            }
        }

        std::fill(dydt.begin(), dydt.end(), 0.0);
        for (std::size_t i = 0; i < total_entities; ++i) {
            set_pos(dydt, 6 * i, get_vel(y, 6 * i));
        }

        const double mu_sc = has_sc() ? (cfg_.g_m3_kg_s2 * cfg_.spacecraft.mass_kg) : 0.0;
        if (!std::isfinite(mu_sc)) {
            fail_status = SimStatus::NumericalError;
            error_out = "non-finite spacecraft mu";
            return false;
        }

        bool has_impact = false;
        double worst_margin = 0.0;
        std::string impact_id;

        auto record_collision = [&](double dist_m, double r_sum_m, std::string_view id) {
            physics::detail::record_impact_candidate(has_impact, worst_margin, impact_id,
                                                     dist_m, r_sum_m, id);
        };

        // pairwise mutual interactions (i < j): newton 3rd law symmetric
        for (std::size_t i = 0; i < total_entities; ++i) {
            const bool i_is_sc = (i == n_b);
            const math::Vec3 r_i = get_pos(y, 6 * i);
            const double mu_i = i_is_sc ? mu_sc : bodies_[i].spec.mu_m3_s2;
            const double rad_i = i_is_sc ? cfg_.spacecraft.min_radius_m : bodies_[i].spec.min_radius_m;

            for (std::size_t j = i + 1; j < total_entities; ++j) {
                const bool j_is_sc = (j == n_b);
                const math::Vec3 r_j = get_pos(y, 6 * j);
                const double mu_j = j_is_sc ? mu_sc : bodies_[j].spec.mu_m3_s2;
                const double rad_j = j_is_sc ? cfg_.spacecraft.min_radius_m : bodies_[j].spec.min_radius_m;

                const math::Vec3 d_ij = r_j - r_i;
                if (!d_ij.is_finite()) {
                    fail_status = SimStatus::NumericalError;
                    error_out = "non-finite pairwise displacement";
                    return false;
                }
                const double dist = physics::detail::safe_norm(d_ij);
                if (!std::isfinite(dist)) {
                    fail_status = SimStatus::NumericalError;
                    error_out = "non-finite pairwise distance";
                    return false;
                }

                // collision checks use active gravitating bodies
                if ((mu_i > 0.0 || mu_j > 0.0) && dist <= rad_i + rad_j) {
                    const std::string cid = j_is_sc
                                                ? bodies_[i].spec.id
                                                : (bodies_[i].spec.id + ":" + bodies_[j].spec.id);
                    record_collision(dist, rad_i + rad_j, cid);
                    continue;
                }
                if (has_impact) {
                    continue;
                }

                const math::Vec3 u_ij = d_ij / dist;
                if (mu_j > 0.0) {
                    double mag_i = 0.0;
                    if (!physics::detail::safe_scaled_mu_over_r2(mu_j, 1.0, dist, mag_i)) {
                        fail_status = SimStatus::NumericalError;
                        error_out = "pairwise acceleration overflow or underflow";
                        return false;
                    }
                    const math::Vec3 a_i = get_vel(dydt, 6 * i) + u_ij * mag_i;
                    if (!a_i.is_finite()) {
                        fail_status = SimStatus::NumericalError;
                        error_out = "non-finite body acceleration";
                        return false;
                    }
                    set_vel(dydt, 6 * i, a_i);
                }
                if (mu_i > 0.0) {
                    double mag_j = 0.0;
                    if (!physics::detail::safe_scaled_mu_over_r2(mu_i, 1.0, dist, mag_j)) {
                        fail_status = SimStatus::NumericalError;
                        error_out = "pairwise acceleration overflow or underflow";
                        return false;
                    }
                    const math::Vec3 a_j = get_vel(dydt, 6 * j) - u_ij * mag_j;
                    if (!a_j.is_finite()) {
                        fail_status = SimStatus::NumericalError;
                        error_out = "non-finite body acceleration";
                        return false;
                    }
                    set_vel(dydt, 6 * j, a_j);
                }
            }
        }

        if (has_impact) {
            fail_status = SimStatus::ImpactOrSingularity;
            impact_id_out = impact_id;
            error_out = "impact or singularity involving: " + impact_id;
            return false;
        }
        return true;
    }

    // pure read-only derived telemetry calculation (never calls abort_run)
    bool try_compute_derived_telemetry(ClosedNBodySnapshot& out,
                                       SimStatus& fail_status,
                                       std::string& impact_id,
                                       std::string& err) const {
        std::vector<double> dydt(state_.size(), 0.0);
        if (!eval_rhs(state_, dydt, fail_status, impact_id, err)) {
            return false;
        }

        const std::size_t n_b = body_count();
        out.bodies.resize(n_b);
        math::Vec3 p_tot{0.0, 0.0, 0.0};
        math::Vec3 l_tot{0.0, 0.0, 0.0};
        double ke = 0.0;
        double pe = 0.0;

        for (std::size_t i = 0; i < n_b; ++i) {
            const math::Vec3 r = get_pos(state_, 6 * i);
            const math::Vec3 v = get_vel(state_, 6 * i);
            const math::Vec3 a = get_vel(dydt, 6 * i);
            const double m = bodies_[i].mass_kg;
            out.bodies[i] = {bodies_[i].spec, m, r, v, a};
            const math::Vec3 pi = v * m;
            p_tot += pi;
            l_tot += r.cross(pi);
            ke += 0.5 * m * v.norm_sq();
        }

        const bool sc_massive = has_sc() && cfg_.spacecraft.mass_kg > 0.0;
        if (has_sc()) {
            const math::Vec3 r_sc = get_pos(state_, sc_offset());
            const math::Vec3 v_sc = get_vel(state_, sc_offset());
            const math::Vec3 a_sc = get_vel(dydt, sc_offset());
            out.has_spacecraft = true;
            out.spacecraft_mass_kg = cfg_.spacecraft.mass_kg;
            out.spacecraft_position_i_m = r_sc;
            out.spacecraft_velocity_i_m_s = v_sc;
            out.spacecraft_acceleration_i_m_s2 = a_sc;
            if (sc_massive) {
                const math::Vec3 p_sc = v_sc * cfg_.spacecraft.mass_kg;
                p_tot += p_sc;
                l_tot += r_sc.cross(p_sc);
                ke += 0.5 * cfg_.spacecraft.mass_kg * v_sc.norm_sq();
            }
        } else {
            out.has_spacecraft = false;
        }

        // mutual potential energy -sum_{i < j} m_i * mu_j / dist_ij
        for (std::size_t i = 0; i < n_b; ++i) {
            const math::Vec3 r_i = get_pos(state_, 6 * i);
            for (std::size_t j = i + 1; j < n_b; ++j) {
                if (bodies_[i].spec.mu_m3_s2 == 0.0 && bodies_[j].spec.mu_m3_s2 == 0.0) {
                    continue;
                }
                const double dist = physics::detail::safe_norm(get_pos(state_, 6 * j) - r_i);
                if (!std::isfinite(dist) || dist <= 0.0) {
                    fail_status = SimStatus::NumericalError;
                    impact_id.clear();
                    err = "invalid pairwise distance in potential telemetry";
                    return false;
                }
                pe += -(bodies_[i].mass_kg * bodies_[j].spec.mu_m3_s2) / dist;
            }
            if (sc_massive && bodies_[i].spec.mu_m3_s2 > 0.0) {
                const double dist = physics::detail::safe_norm(get_pos(state_, sc_offset()) - r_i);
                if (!std::isfinite(dist) || dist <= 0.0) {
                    fail_status = SimStatus::NumericalError;
                    impact_id.clear();
                    err = "invalid spacecraft distance in potential telemetry";
                    return false;
                }
                pe += -(cfg_.spacecraft.mass_kg * bodies_[i].spec.mu_m3_s2) / dist;
            }
        }

        const double e_tot = ke + pe;
        if (!p_tot.is_finite() || !l_tot.is_finite() || !std::isfinite(e_tot)) {
            fail_status = SimStatus::NumericalError;
            impact_id.clear();
            err = "non-finite conservation telemetry";
            return false;
        }

        out.total_linear_momentum_kg_m_s = p_tot;
        out.total_angular_momentum_kg_m2_s = l_tot;
        out.total_mechanical_energy_j = e_tot;
        return true;
    }

    bool refresh_telemetry(SimStatus target_status) {
        ClosedNBodySnapshot derived{};
        SimStatus fail_status = SimStatus::NumericalError;
        std::string impact_id;
        std::string err;
        if (!try_compute_derived_telemetry(derived, fail_status, impact_id, err)) {
            (void)abort_run(fail_status, impact_id, err);
            return false;
        }

        snap_.status = target_status;
        snap_.time_s = t_s_;
        snap_.bodies = std::move(derived.bodies);
        snap_.has_spacecraft = derived.has_spacecraft;
        snap_.spacecraft_mass_kg = derived.spacecraft_mass_kg;
        snap_.spacecraft_position_i_m = derived.spacecraft_position_i_m;
        snap_.spacecraft_velocity_i_m_s = derived.spacecraft_velocity_i_m_s;
        snap_.spacecraft_acceleration_i_m_s2 = derived.spacecraft_acceleration_i_m_s2;
        snap_.total_linear_momentum_kg_m_s = derived.total_linear_momentum_kg_m_s;
        snap_.total_angular_momentum_kg_m2_s = derived.total_angular_momentum_kg_m2_s;
        snap_.total_mechanical_energy_j = derived.total_mechanical_energy_j;
        snap_.derived_telemetry_valid = true;
        snap_.impact_body_id.clear();
        snap_.error.clear();
        return true;
    }
};

} // namespace warpcad::simulation
