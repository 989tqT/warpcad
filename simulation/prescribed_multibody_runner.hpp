#pragma once

#include "core/math/vec3.hpp"
#include "core/time/time_scales.hpp"
#include "environment/celestial_body.hpp"
#include "environment/ephemeris_provider.hpp"
#include "physics/dynamics/translational_state.hpp"
#include "physics/gravity/multi_body_gravity.hpp"
#include "physics/integrators/rk45.hpp"
#include "simulation/simulation_state.hpp"

#include <cmath>
#include <cstddef>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace warpcad::simulation {

struct PrescribedMultiBodyConfig {
    time::TdbEpoch epoch_tdb0{};
    double dry_mass_kg = 1000.0;
    physics::State7 initial_state{};
    std::vector<environment::CelestialBodySpec> bodies{};
    const environment::IEphemerisProvider* ephemeris = nullptr;
    // true only when all ephemeris positions are fixed in f_i and central_body_id is empty
    bool bodies_are_static = false;
    // optional: empty uses direct barycentric gravity in f_i; non-empty uses battin f(q) relative to body
    std::string central_body_id{};
    physics::Rk45Config rk45{};
};

struct PrescribedMultiBodySnapshot {
    SimStatus status = SimStatus::Ready;
    double time_s = 0.0;
    time::TdbEpoch epoch_tdb{};
    physics::State7 state{};
    math::Vec3 acceleration_m_s2{};
    double total_mass_kg = 0.0;
    math::Vec3 linear_momentum_kg_m_s{};
    math::Vec3 angular_momentum_kg_m2_s{};
    double specific_mechanical_energy_j_kg = 0.0;
    double total_mechanical_energy_j = 0.0;
    physics::ConservationStatus conservation{};
    environment::EphemerisProvenance ephemeris_provenance{};
    std::string impact_body_id{};
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
    std::string error{};
};

// owns spacecraft state only and queries read-only ephemeris provider at tdb epoch
// never used as the closed mutual n-body runner
class PrescribedMultiBodyRunner {
public:
    explicit PrescribedMultiBodyRunner(PrescribedMultiBodyConfig cfg) : cfg_(std::move(cfg)) {
        init();
    }

    PrescribedMultiBodySnapshot snapshot() const { return snap_; }

    SimStatus run_until(double t_end_s) {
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

        snap_.status = SimStatus::Running;
        std::vector<physics::ActiveBodyState> scratch_bodies(cfg_.bodies.size());

        auto last_fail_status = SimStatus::NumericalError;
        std::string last_impact_id;
        std::string last_error;

        auto rhs = [&](double t_s, const physics::State7& y, physics::State7& dydt) -> bool {
            if (!std::isfinite(t_s) || !y.is_finite()) {
                last_fail_status = SimStatus::NumericalError;
                last_error = "non-finite time or spacecraft state";
                return false;
            }
            const auto grav = evaluate_gravity_at(t_s, y.position(), scratch_bodies,
                                                    last_fail_status, last_impact_id, last_error);
            if (!grav.ok) {
                return false;
            }
            const math::Vec3 v = y.velocity();
            const math::Vec3 a = grav.acceleration_m_s2;
            dydt = {v.x, v.y, v.z, a.x, a.y, a.z, 0.0};
            return dydt.is_finite();
        };

        const auto res = physics::rk45_integrate(t_s_, t_end_s, y_, cfg_.rk45, rhs, h_hint_s_);
        snap_.accepted_steps += res.accepted_steps;
        snap_.rejected_steps += res.rejected_steps;

        if (res.status != physics::IntegratorStatus::Ok) {
            if (res.status == physics::IntegratorStatus::StepSizeUnderflow) {
                snap_.status = SimStatus::StepSizeUnderflow;
                snap_.error = "rk45 step size underflow";
            } else if (res.status == physics::IntegratorStatus::MaxStepsExceeded) {
                snap_.status = SimStatus::MaxStepsExceeded;
                snap_.error = "rk45 max total steps exceeded";
            } else if (res.status == physics::IntegratorStatus::InvalidConfig) {
                snap_.status = SimStatus::InvalidConfig;
                snap_.error = "invalid rk45 configuration";
            } else {
                snap_.status = last_fail_status;
                snap_.impact_body_id = (last_fail_status == SimStatus::ImpactOrSingularity)
                                           ? last_impact_id
                                           : std::string{};
                snap_.error = last_error.empty() ? "rhs evaluation failure" : last_error;
            }
            return snap_.status;
        }

        t_s_ = res.t_s;
        y_ = res.state;
        h_hint_s_ = res.next_h_s;
        if (!refresh_telemetry(SimStatus::Completed)) {
            return snap_.status;
        }
        return snap_.status;
    }

private:
    PrescribedMultiBodyConfig cfg_{};
    std::vector<physics::ActiveBodyState> initial_bodies_{};
    double t_s_ = 0.0;
    double h_hint_s_ = 0.0;
    physics::State7 y_{};
    PrescribedMultiBodySnapshot snap_{};

    void init() {
        snap_.status = SimStatus::InvalidConfig;
        if (cfg_.ephemeris == nullptr) {
            snap_.error = "ephemeris provider must not be null";
            return;
        }
        try {
            snap_.ephemeris_provenance = cfg_.ephemeris->provenance();
            snap_.ephemeris_provenance.validate();
        } catch (const std::domain_error& ex) {
            snap_.error = ex.what();
            return;
        }
        if (!time::is_valid_uniform_epoch(cfg_.epoch_tdb0.raw)) {
            snap_.error = "epoch_tdb0 must be canonical normalized tdb epoch";
            return;
        }
        if (!std::isfinite(cfg_.dry_mass_kg) || cfg_.dry_mass_kg <= 0.0) {
            snap_.error = "dry_mass_kg must be finite and positive";
            return;
        }
        if (!cfg_.initial_state.is_finite() || cfg_.initial_state.m_prop < 0.0) {
            snap_.error = "initial_state must be finite with m_prop >= 0";
            return;
        }
        if (!cfg_.rk45.is_valid()) {
            snap_.error = "invalid rk45 config";
            return;
        }

        std::set<std::string, std::less<>> seen_ids;
        for (const auto& spec : cfg_.bodies) {
            try {
                spec.validate();
            } catch (const std::domain_error& ex) {
                snap_.error = ex.what();
                return;
            }
            if (!seen_ids.insert(spec.id).second) {
                snap_.error = "duplicate celestial body id: " + spec.id;
                return;
            }
        }
        if (!cfg_.central_body_id.empty() && !seen_ids.contains(cfg_.central_body_id)) {
            snap_.error = "central_body_id not found in bodies";
            return;
        }

        // query initial body snapshot at t0
        initial_bodies_.resize(cfg_.bodies.size());
        SimStatus fail_status = SimStatus::NumericalError;
        std::string impact_id;
        std::string err;
        if (!query_bodies_at(0.0, initial_bodies_, fail_status, err)) {
            snap_.status = fail_status;
            snap_.error = err;
            return;
        }

        // static energy conservation strictly requires fixed barycentric positions
        snap_.conservation = {};
        if (cfg_.bodies_are_static && cfg_.central_body_id.empty()) {
            snap_.conservation.total_mechanical_energy = physics::ConservationTag::ConservedCheck;
            snap_.conservation.orbital_specific_energy = physics::ConservationTag::ConservedCheck;
        }

        y_ = cfg_.initial_state;
        t_s_ = 0.0;
        h_hint_s_ = cfg_.rk45.h_initial_s;
        (void)impact_id;
        (void)refresh_telemetry(SimStatus::Ready);
    }

    bool query_bodies_at(double t_s,
                         std::vector<physics::ActiveBodyState>& out_bodies,
                         SimStatus& fail_status,
                         std::string& error_out) const {
        time::TdbEpoch epoch{};
        try {
            epoch = time::TdbEpoch::from_split(
                cfg_.epoch_tdb0.raw.day_index, cfg_.epoch_tdb0.raw.seconds_of_day + t_s);
        } catch (const std::exception& ex) {
            fail_status = SimStatus::NumericalError;
            error_out = ex.what();
            return false;
        }

        for (std::size_t i = 0; i < cfg_.bodies.size(); ++i) {
            const auto q = cfg_.ephemeris->query(cfg_.bodies[i].id, epoch);
            if (!q.ok || !q.position_i_m.is_finite() || !q.velocity_i_m_s.is_finite()) {
                fail_status = SimStatus::NumericalError;
                error_out = q.error.empty()
                                ? ("ephemeris query failed for body: " + cfg_.bodies[i].id)
                                : q.error;
                return false;
            }
            if (cfg_.bodies_are_static && t_s > 0.0 && i < initial_bodies_.size()) {
                const math::Vec3& p0 = initial_bodies_[i].position_i_m;
                if (q.position_i_m.x != p0.x || q.position_i_m.y != p0.y || q.position_i_m.z != p0.z) {
                    fail_status = SimStatus::InvalidConfig;
                    error_out = "bodies_are_static=true violated by moving ephemeris for body: " +
                                cfg_.bodies[i].id;
                    return false;
                }
            }
            out_bodies[i] = {cfg_.bodies[i], q.position_i_m};
        }
        return true;
    }

    physics::MultiBodyGravityResult evaluate_gravity_at(
        double t_s,
        const math::Vec3& r_m,
        std::vector<physics::ActiveBodyState>& scratch_bodies,
        SimStatus& fail_status,
        std::string& impact_id_out,
        std::string& error_out) const {
        if (!query_bodies_at(t_s, scratch_bodies, fail_status, error_out)) {
            return {false, physics::MultiBodyGravityStatus::NumericalError, {}, {}, error_out};
        }
        const auto grav = cfg_.central_body_id.empty()
                              ? physics::direct_barycentric_gravity(r_m, scratch_bodies)
                              : physics::central_body_relative_gravity_battin(
                                    r_m, cfg_.central_body_id, scratch_bodies);
        if (!grav.ok) {
            if (grav.status == physics::MultiBodyGravityStatus::ImpactOrSingularity) {
                fail_status = SimStatus::ImpactOrSingularity;
                impact_id_out = grav.impact_body_id;
            } else if (grav.status == physics::MultiBodyGravityStatus::InvalidInput) {
                fail_status = SimStatus::InvalidConfig;
            } else {
                fail_status = SimStatus::NumericalError;
            }
            error_out = grav.error;
        }
        return grav;
    }

    bool refresh_telemetry(SimStatus target_status) {
        std::vector<physics::ActiveBodyState> bodies_now(cfg_.bodies.size());
        SimStatus fail_status = SimStatus::NumericalError;
        std::string impact_id;
        std::string err;

        const auto grav = evaluate_gravity_at(t_s_, y_.position(), bodies_now, fail_status, impact_id, err);
        if (!grav.ok) {
            snap_.status = fail_status;
            snap_.impact_body_id = (fail_status == SimStatus::ImpactOrSingularity) ? impact_id : std::string{};
            snap_.error = err;
            return false;
        }

        const auto pot = physics::multi_body_potential(y_.position(), bodies_now);
        if (!pot.ok) {
            snap_.status = (pot.status == physics::MultiBodyGravityStatus::ImpactOrSingularity)
                               ? SimStatus::ImpactOrSingularity
                               : SimStatus::NumericalError;
            snap_.impact_body_id = pot.impact_body_id;
            snap_.error = pot.error;
            return false;
        }

        const math::Vec3 r = y_.position();
        const math::Vec3 v = y_.velocity();
        const double m = y_.total_mass(cfg_.dry_mass_kg);
        const double eps = 0.5 * v.norm_sq() + pot.potential_j_kg;
        if (!std::isfinite(m) || m <= 0.0 || !std::isfinite(eps)) {
            snap_.status = SimStatus::NumericalError;
            snap_.error = "non-finite mass or specific energy telemetry";
            return false;
        }

        snap_.status = target_status;
        snap_.time_s = t_s_;
        snap_.epoch_tdb = time::TdbEpoch::from_split(
            cfg_.epoch_tdb0.raw.day_index, cfg_.epoch_tdb0.raw.seconds_of_day + t_s_);
        snap_.state = y_;
        snap_.acceleration_m_s2 = grav.acceleration_m_s2;
        snap_.total_mass_kg = m;
        snap_.linear_momentum_kg_m_s = v * m;
        snap_.angular_momentum_kg_m2_s = r.cross(v * m);
        snap_.specific_mechanical_energy_j_kg = eps;
        snap_.total_mechanical_energy_j = eps * m;
        snap_.impact_body_id.clear();
        snap_.error.clear();
        return true;
    }
};

} // namespace warpcad::simulation
