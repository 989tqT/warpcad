#pragma once

#include "physics/dynamics/translational_state.hpp"
#include "physics/gravity/point_mass_gravity.hpp"
#include "physics/integrators/rk4.hpp"
#include "physics/integrators/rk45.hpp"
#include "physics/propulsion/propellant_flow.hpp"
#include "simulation/scenario.hpp"
#include "simulation/simulation_state.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>

namespace warpcad::simulation {

// deterministic point-mass 3-dof runner owning all solver state internally
class SimulationRunner {
public:
    explicit SimulationRunner(ScenarioConfig config) : config_(std::move(config)) {
        reset();
    }

    void reset() {
        config_.validate();
        t_s_ = 0.0;
        state_ = {
            config_.initial_position_m.x,
            config_.initial_position_m.y,
            config_.initial_position_m.z,
            config_.initial_velocity_m_s.x,
            config_.initial_velocity_m_s.y,
            config_.initial_velocity_m_s.z,
            config_.initial_propellant_mass_kg,
        };
        rk45_h_hint_ = config_.rk45.h_initial_s;
        accepted_steps_ = 0;
        rejected_steps_ = 0;
        engine_flameout_ = false;
        status_ = SimStatus::Ready;
        error_.clear();

        if (config_.central_body.mu_m3_s2 > 0.0 &&
            state_.position().norm() <= config_.central_body.min_radius_m) {
            status_ = SimStatus::ImpactOrSingularity;
            error_ = "initial position lies inside central body min_radius_m";
        }
    }

    SimStatus status() const { return status_; }

    SimulationSnapshot snapshot() const {
        SimulationSnapshot snap;
        snap.status = status_;
        snap.engine_flameout = engine_flameout_;
        snap.accepted_steps = accepted_steps_;
        snap.rejected_steps = rejected_steps_;
        snap.error = error_;
        snap.telemetry = build_telemetry();
        return snap;
    }

    // advance deterministically from current t_s_ to target_t_s, splitting at all events
    SimStatus run_until(double target_t_s) {
        if (status_ == SimStatus::ImpactOrSingularity ||
            status_ == SimStatus::StepSizeUnderflow ||
            status_ == SimStatus::MaxStepsExceeded ||
            status_ == SimStatus::NumericalError ||
            status_ == SimStatus::InvalidConfig) {
            return status_;
        }
        if (!std::isfinite(target_t_s) || target_t_s < t_s_) {
            status_ = SimStatus::InvalidConfig;
            error_ = "target_t_s must be finite and >= current time";
            return status_;
        }
        if (target_t_s == t_s_) {
            status_ = SimStatus::Completed;
            return status_;
        }

        status_ = SimStatus::Running;
        std::size_t segment_guard = 0;
        const std::size_t max_segments = 16 + 4 * (config_.burn_windows.size() + config_.external_pulses.size());

        while (t_s_ < target_t_s) {
            if (++segment_guard > max_segments) {
                status_ = SimStatus::MaxStepsExceeded;
                error_ = "exceeded maximum event segment splits";
                return status_;
            }

            const bool burn_active = is_burn_active_at(t_s_) && !engine_flameout_ && state_.m_prop > 0.0;
            const auto thrust_now = physics::evaluate_engine_thrust(config_.engine, burn_active, state_.m_prop);
            const math::Vec3 ext_force = external_force_at(t_s_);

            // find earliest discontinuous event strictly inside (t_s_, target_t_s]
            double t_seg_end = target_t_s;
            bool ends_at_flameout = false;

            auto consider_event = [&](double t_ev) {
                if (t_ev > t_s_ && t_ev < t_seg_end) {
                    t_seg_end = t_ev;
                    ends_at_flameout = false;
                }
            };

            for (const auto& bw : config_.burn_windows) {
                consider_event(bw.start_s);
                consider_event(bw.end_s);
            }
            for (const auto& ep : config_.external_pulses) {
                consider_event(ep.start_s);
                consider_event(ep.end_s);
            }

            if (thrust_now.mass_flow_kg_s > 0.0) {
                const double dt_burn = physics::remaining_burn_time_s(state_.m_prop, thrust_now.mass_flow_kg_s);
                const double t_flameout = t_s_ + dt_burn;
                if (t_flameout <= t_seg_end) {
                    t_seg_end = std::max(t_s_, t_flameout);
                    ends_at_flameout = true;
                }
            }

            // integrate smooth segment with frozen active thrust and external force
            if (t_seg_end > t_s_) {
                const auto seg_status = integrate_smooth_segment(t_s_, t_seg_end, thrust_now, ext_force);
                if (seg_status != SimStatus::Running) {
                    status_ = seg_status;
                    return status_;
                }
            }

            if (ends_at_flameout) {
                // exact event boundary: propellant reached depletion at t_flameout
                state_.m_prop = 0.0;
                engine_flameout_ = true;
            } else if (state_.m_prop < 0.0) {
                // unclipped negative mass is strictly forbidden
                status_ = SimStatus::NumericalError;
                error_ = "propellant mass became negative outside flameout event";
                return status_;
            }
        }

        status_ = SimStatus::Completed;
        return status_;
    }

    SimStatus step(double dt_s) {
        if (!std::isfinite(dt_s) || dt_s <= 0.0) {
            status_ = SimStatus::InvalidConfig;
            error_ = "step dt_s must be finite and positive";
            return status_;
        }
        return run_until(t_s_ + dt_s);
    }

private:
    ScenarioConfig config_;
    double t_s_ = 0.0;
    physics::State7 state_{};
    double rk45_h_hint_ = 1.0;
    std::size_t accepted_steps_ = 0;
    std::size_t rejected_steps_ = 0;
    bool engine_flameout_ = false;
    SimStatus status_ = SimStatus::Ready;
    std::string error_{};

    // half-open intervals [start_s, end_s) give unambiguous event state at boundaries
    bool is_burn_active_at(double t) const {
        for (const auto& bw : config_.burn_windows) {
            if (t >= bw.start_s && t < bw.end_s) {
                return true;
            }
        }
        return false;
    }

    math::Vec3 external_force_at(double t) const {
        math::Vec3 sum{};
        for (const auto& ep : config_.external_pulses) {
            if (t >= ep.start_s && t < ep.end_s) {
                sum += ep.force_n;
            }
        }
        return sum;
    }

    SimStatus integrate_smooth_segment(double t0,
                                       double t1,
                                       const physics::ThrustEval& thrust,
                                       const math::Vec3& ext_force) {
        bool hit_impact = false;
        auto rhs = [&](double /*t*/, const physics::State7& y, physics::State7& dy) -> bool {
            const double m_total = y.total_mass(config_.dry_mass_kg);
            if (!std::isfinite(m_total) || m_total <= 0.0 || y.m_prop < -1e-12) {
                return false;
            }
            const auto grav = physics::point_mass_gravity(config_.central_body, y.position());
            if (!grav.ok) {
                if (config_.central_body.mu_m3_s2 > 0.0 && y.position().is_finite() &&
                    y.position().norm() <= config_.central_body.min_radius_m) {
                    hit_impact = true;
                }
                return false;
            }
            const math::Vec3 accel = grav.acceleration_m_s2 + (thrust.force_n + ext_force) / m_total;
            if (!accel.is_finite()) {
                return false;
            }
            dy = {y.vx, y.vy, y.vz, accel.x, accel.y, accel.z, -thrust.mass_flow_kg_s};
            return dy.is_finite();
        };

        if (config_.integrator == IntegratorKind::Rk4) {
            double t = t0;
            while (t < t1) {
                if (accepted_steps_ >= config_.rk4_max_steps) {
                    error_ = "rk4 exceeded max_steps limit";
                    return SimStatus::MaxStepsExceeded;
                }
                const double remaining = t1 - t;
                const bool is_final = config_.rk4_step_s >= remaining;
                const double h = is_final ? remaining : config_.rk4_step_s;
                hit_impact = false;
                const auto res = physics::rk4_step(t, h, state_, rhs);
                if (res.status != physics::IntegratorStatus::Ok) {
                    return map_rhs_failure(res.status, hit_impact);
                }
                state_ = res.state;
                t = is_final ? t1 : res.next_t_s;
                ++accepted_steps_;
            }
            t_s_ = t1;
            return SimStatus::Running;
        }

        hit_impact = false;
        const auto res = physics::rk45_integrate(t0, t1, state_, config_.rk45, rhs, rk45_h_hint_);
        accepted_steps_ += res.accepted_steps;
        rejected_steps_ += res.rejected_steps;
        if (res.status != physics::IntegratorStatus::Ok) {
            if (res.status == physics::IntegratorStatus::StepSizeUnderflow) {
                error_ = "rk45 step size underflow below h_min_s";
                return SimStatus::StepSizeUnderflow;
            }
            if (res.status == physics::IntegratorStatus::MaxStepsExceeded) {
                error_ = "rk45 exceeded max_total_steps limit";
                return SimStatus::MaxStepsExceeded;
            }
            return map_rhs_failure(res.status, hit_impact);
        }
        state_ = res.state;
        t_s_ = t1;
        rk45_h_hint_ = res.next_h_s;
        return SimStatus::Running;
    }

    SimStatus map_rhs_failure(physics::IntegratorStatus st, bool hit_impact) {
        if (st == physics::IntegratorStatus::RhsError) {
            if (hit_impact) {
                error_ = "central body impact or gravity singularity";
                return SimStatus::ImpactOrSingularity;
            }
            error_ = "rhs evaluation failed or produced non-finite state";
            return SimStatus::NumericalError;
        }
        error_ = "invalid integrator configuration";
        return SimStatus::InvalidConfig;
    }

    physics::TranslationalTelemetry build_telemetry() const {
        physics::TranslationalTelemetry tm;
        tm.time_s = t_s_;
        tm.position_m = state_.position();
        tm.velocity_m_s = state_.velocity();
        tm.dry_mass_kg = config_.dry_mass_kg;
        tm.propellant_mass_kg = state_.m_prop;
        tm.total_mass_kg = state_.total_mass(config_.dry_mass_kg);

        const auto grav = physics::point_mass_gravity(config_.central_body, tm.position_m);
        const bool burn_active = is_burn_active_at(t_s_) && !engine_flameout_ && state_.m_prop > 0.0;
        const auto thrust = physics::evaluate_engine_thrust(config_.engine, burn_active, state_.m_prop);
        const math::Vec3 ext_force = external_force_at(t_s_);

        tm.gravity_force_n = grav.ok ? (grav.acceleration_m_s2 * tm.total_mass_kg) : math::Vec3{};
        tm.thrust_force_n = thrust.force_n;
        tm.external_force_n = ext_force;
        if (grav.ok && tm.total_mass_kg > 0.0) {
            tm.acceleration_m_s2 = grav.acceleration_m_s2 + (thrust.force_n + ext_force) / tm.total_mass_kg;
        }

        tm.linear_momentum_kg_m_s = tm.velocity_m_s * tm.total_mass_kg;
        tm.angular_momentum_kg_m2_s = tm.position_m.cross(tm.linear_momentum_kg_m_s);

        const double v2 = tm.velocity_m_s.norm_sq();
        const double r = tm.position_m.norm();
        const double pot = (config_.central_body.mu_m3_s2 > 0.0 && r > 0.0)
                               ? (-config_.central_body.mu_m3_s2 / r)
                               : 0.0;
        tm.orbital_specific_energy_j_kg = 0.5 * v2 + pot;
        tm.total_mechanical_energy_j = tm.total_mass_kg * tm.orbital_specific_energy_j_kg;

        const bool has_non_conservative = (thrust.force_n.norm_sq() > 0.0) || (ext_force.norm_sq() > 0.0);
        const bool any_burn_or_ext = has_non_conservative || !config_.burn_windows.empty() || !config_.external_pulses.empty();
        const bool is_free_space = config_.central_body.mu_m3_s2 == 0.0;

        tm.conservation.linear_momentum = (!any_burn_or_ext && is_free_space)
                                              ? physics::ConservationTag::ConservedCheck
                                              : physics::ConservationTag::DiagnosticOnly;
        tm.conservation.angular_momentum = (!any_burn_or_ext)
                                               ? physics::ConservationTag::ConservedCheck
                                               : physics::ConservationTag::DiagnosticOnly;
        tm.conservation.orbital_specific_energy = (!any_burn_or_ext)
                                                      ? physics::ConservationTag::ConservedCheck
                                                      : physics::ConservationTag::DiagnosticOnly;
        tm.conservation.total_mechanical_energy = (!any_burn_or_ext)
                                                      ? physics::ConservationTag::ConservedCheck
                                                      : physics::ConservationTag::DiagnosticOnly;
        return tm;
    }
};

} // namespace warpcad::simulation
