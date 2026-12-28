#pragma once

#include "cad/assembly/spacecraft_assembly.hpp"
#include "physics/dynamics/rigid_body_state.hpp"
#include "physics/gravity/point_mass_gravity.hpp"
#include "physics/integrators/rigid_body_rk45.hpp"
#include "physics/propulsion/body_thruster.hpp"
#include "simulation/scenario.hpp"
#include "simulation/simulation_state.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace warpcad::simulation {

struct ThrusterBurnWindow {
    std::size_t thruster_index = 0;
    double start_s = 0.0;
    double end_s = 0.0;
    double throttle = 0.0;  // [0, 1]

    void validate(std::size_t thruster_count) const {
        if (thruster_index >= thruster_count) {
            throw std::out_of_range("thruster burn window index out of range");
        }
        if (!std::isfinite(start_s) || !std::isfinite(end_s) || end_s <= start_s) {
            throw std::domain_error("thruster burn window must satisfy finite start_s < end_s");
        }
        if (!std::isfinite(throttle) || throttle < 0.0 || throttle > 1.0) {
            throw std::domain_error("thruster burn window throttle must be finite and in [0, 1]");
        }
    }
};

struct RigidBodyScenarioConfig {
    physics::CentralBody central_body = physics::vacuum_zero_gravity();
    physics::RotationalMode rotational_mode = physics::RotationalMode::ConstantInertia;
    math::Vec3 initial_r_cm_i_m{};
    math::Vec3 initial_v_cm_i_m_s{};
    math::Quat initial_q_bi = math::Quat::identity();
    math::Vec3 initial_omega_b_rad_s{};
    std::vector<double> initial_tank_masses_kg{};
    // optional cross-check override; when empty, assembly ThrusterMount values are authoritative
    std::vector<double> thruster_max_thrust_vac_n{};
    std::vector<ThrusterBurnWindow> thruster_burns{};
    std::vector<ExternalForcePulse> external_pulses{};
    physics::RigidBodyRk45Config rk45{};
};

// immutable coupled 6-dof snapshot exposed to cli/gui/visualization consumers
struct RigidBodySnapshot {
    SimStatus status = SimStatus::Ready;
    bool constant_mass_thrust_approx = false;  // true in constant_inertia mode with active burns
    bool quasi_static_inertia_approx = false;  // true in quasi_static_inertia mode (omits i_dot*w & flux)
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
    std::vector<bool> tank_depleted{};
    physics::RigidBodyTelemetry telemetry{};
    cad::StructuralDatumState structural_datum{};
    math::Vec3 com_in_s_m{};
    math::Vec3 com_dot_in_s_m_s{};
    math::Mat3 inertia_cm_kg_m2 = math::Mat3::zero();
    math::Vec3 net_force_b_n{};
    math::Vec3 net_force_i_n{};
    math::Vec3 net_torque_b_n_m{};
    math::Vec3 angular_accel_b_rad_s2{};
    std::string error{};
};

// coupled 6-dof runner supporting both:
// - constant_inertia (phase 2c): fixed tank masses and constant inertia
// - quasi_static_inertia (phase 2d): per-tank augmented drain, exact depletion splitting,
//   and explicit approximation omitting i_dot*omega and ejected angular-momentum flux
class RigidBodyRunner {
public:
    RigidBodyRunner(const cad::SpacecraftAssembly& assembly, RigidBodyScenarioConfig config)
        : assembly_(assembly), config_(std::move(config)) {
        reset();
    }

    void reset() {
        config_.central_body.validate();
        if (!config_.rk45.is_valid()) {
            throw std::domain_error("invalid rigid-body rk45 configuration");
        }
        if (!config_.initial_r_cm_i_m.is_finite() || !config_.initial_v_cm_i_m_s.is_finite() ||
            !config_.initial_q_bi.is_unit(1e-9) || !config_.initial_omega_b_rad_s.is_finite()) {
            throw std::domain_error("invalid initial rigid-body state");
        }
        if (config_.rotational_mode != physics::RotationalMode::ConstantInertia &&
            config_.rotational_mode != physics::RotationalMode::QuasiStaticInertia) {
            throw std::domain_error("unknown RotationalMode enum value");
        }

        // evaluate initial assembly mass properties and verify authoritative propulsion parameters
        mass_state_ = assembly_.evaluate(config_.initial_tank_masses_kg);
        if (!std::isfinite(mass_state_.total_mass_kg) || mass_state_.total_mass_kg <= 0.0) {
            throw std::domain_error("assembly total mass must be finite and positive");
        }
        if (!physics::validate_rigid_inertia(mass_state_.inertia_cm_kg_m2, inertia_inv_)) {
            throw std::domain_error("assembly inertia tensor is not symmetric positive-definite");
        }

        if (!config_.thruster_max_thrust_vac_n.empty()) {
            if (config_.thruster_max_thrust_vac_n.size() != assembly_.thruster_count()) {
                throw std::invalid_argument("thruster_max_thrust_vac_n size must match assembly thruster count");
            }
            for (std::size_t k = 0; k < config_.thruster_max_thrust_vac_n.size(); ++k) {
                const double override_f = config_.thruster_max_thrust_vac_n[k];
                const double auth_f = mass_state_.thrusters[k].max_thrust_vac_n;
                if (!std::isfinite(override_f) || override_f < 0.0) {
                    throw std::domain_error("thruster max thrust must be finite and non-negative");
                }
                if (std::abs(override_f - auth_f) > 1e-12 * std::max(1.0, std::abs(auth_f))) {
                    throw std::domain_error("thruster_max_thrust_vac_n mismatches authoritative ThrusterMount");
                }
            }
        }

        for (const auto& bw : config_.thruster_burns) {
            bw.validate(assembly_.thruster_count());
            if (config_.rotational_mode == physics::RotationalMode::QuasiStaticInertia) {
                const auto& rt = mass_state_.thrusters[bw.thruster_index];
                if (rt.max_thrust_vac_n * bw.throttle > 0.0) {
                    if (rt.linked_tank_index == cad::ThrusterMount::kNoTank ||
                        rt.linked_tank_index >= assembly_.tank_count()) {
                        throw std::domain_error("active thruster in quasi_static_inertia mode must link to a valid tank");
                    }
                    if (!std::isfinite(rt.isp_vac_s) || rt.isp_vac_s <= 0.0) {
                        throw std::domain_error("active thruster requires positive finite isp_vac_s");
                    }
                }
            }
        }
        for (const auto& ep : config_.external_pulses) {
            ep.validate();
        }

        t_s_ = 0.0;
        state_.r_cm_i = config_.initial_r_cm_i_m;
        state_.v_cm_i = config_.initial_v_cm_i_m_s;
        state_.q_bi = config_.initial_q_bi.normalized();
        state_.omega_b = config_.initial_omega_b_rad_s;
        state_.tank_masses_kg = config_.initial_tank_masses_kg;

        tank_depleted_.assign(assembly_.tank_count(), false);
        for (std::size_t i = 0; i < state_.tank_masses_kg.size(); ++i) {
            if (state_.tank_masses_kg[i] == 0.0) {
                tank_depleted_[i] = true;
            }
        }

        rk45_h_hint_ = config_.rk45.h_initial_s;
        max_quat_norm_drift_ = 0.0;
        accepted_steps_ = 0;
        rejected_steps_ = 0;
        status_ = SimStatus::Ready;
        error_.clear();

        if (config_.central_body.mu_m3_s2 > 0.0 &&
            state_.r_cm_i.norm() <= config_.central_body.min_radius_m) {
            status_ = SimStatus::ImpactOrSingularity;
            error_ = "initial com position lies inside central body min_radius_m";
        }
    }

    SimStatus status() const { return status_; }

    RigidBodySnapshot snapshot() const {
        RigidBodySnapshot snap;
        snap.status = status_;
        const bool is_qs = (config_.rotational_mode == physics::RotationalMode::QuasiStaticInertia);
        snap.constant_mass_thrust_approx = !is_qs && !config_.thruster_burns.empty();
        snap.quasi_static_inertia_approx = is_qs;
        snap.accepted_steps = accepted_steps_;
        snap.rejected_steps = rejected_steps_;
        snap.tank_depleted = tank_depleted_;
        snap.error = error_;

        const auto ms = is_qs ? assembly_.evaluate(state_.tank_masses_kg) : mass_state_;
        math::Mat3 i_inv = inertia_inv_;
        if (is_qs) {
            (void)physics::validate_rigid_inertia(ms.inertia_cm_kg_m2, i_inv);
        }

        snap.com_in_s_m = ms.com_in_s_m;
        snap.inertia_cm_kg_m2 = ms.inertia_cm_kg_m2;

        const auto throttles = throttles_at(t_s_);
        const math::Vec3 ext_i = external_force_at(t_s_);

        math::Vec3 net_force_b{};
        math::Vec3 net_force_i{};
        math::Vec3 net_torque_b{};
        math::Vec3 com_dot_s{};

        if (is_qs) {
            const auto vw = physics::evaluate_variable_mass_thrusters(
                ms.thrusters, throttles, state_.tank_masses_kg, state_.q_bi);
            net_force_b = vw.net_force_b_n;
            net_force_i = vw.net_force_i_n + ext_i;
            net_torque_b = vw.net_torque_b_n_m;
            std::vector<double> signed_mdot(vw.tank_mass_flows_kg_s.size(), 0.0);
            for (std::size_t i = 0; i < signed_mdot.size(); ++i) {
                signed_mdot[i] = -vw.tank_mass_flows_kg_s[i];
            }
            com_dot_s = assembly_.evaluate_com_velocity_in_s(state_.tank_masses_kg, signed_mdot, ms);
        } else {
            const auto wrench = physics::evaluate_body_thrusters(
                ms.thrusters, authoritative_max_thrusts(ms), throttles, state_.q_bi);
            net_force_b = wrench.net_force_b_n;
            net_force_i = wrench.net_force_i_n + ext_i;
            net_torque_b = wrench.net_torque_b_n_m;
        }

        snap.com_dot_in_s_m_s = com_dot_s;
        snap.net_force_b_n = net_force_b;
        snap.net_force_i_n = net_force_i;
        snap.net_torque_b_n_m = net_torque_b;
        snap.angular_accel_b_rad_s2 = physics::rigid_body_omega_dot(
            ms.inertia_cm_kg_m2, i_inv, state_.omega_b, net_torque_b);
        snap.structural_datum = cad::reconstruct_structural_datum(
            state_.r_cm_i, state_.v_cm_i, state_.q_bi, state_.omega_b, ms.com_in_s_m, com_dot_s);

        auto& tm = snap.telemetry;
        tm.time_s = t_s_;
        tm.state = state_;
        tm.total_mass_kg = ms.total_mass_kg;
        tm.spin_angular_momentum_i = physics::spin_angular_momentum_inertial(
            state_.q_bi, ms.inertia_cm_kg_m2, state_.omega_b);
        tm.rotational_kinetic_energy_j = physics::rotational_kinetic_energy_j(
            ms.inertia_cm_kg_m2, state_.omega_b);
        const math::Vec3 p_i = state_.v_cm_i * ms.total_mass_kg;
        tm.orbital_angular_momentum_i = state_.r_cm_i.cross(p_i);

        const double v2 = state_.v_cm_i.norm_sq();
        const double r = state_.r_cm_i.norm();
        const double pot = (config_.central_body.mu_m3_s2 > 0.0 && r > 0.0)
                               ? (-config_.central_body.mu_m3_s2 / r)
                               : 0.0;
        tm.orbital_specific_energy_j_kg = 0.5 * v2 + pot;
        tm.max_quat_norm_drift = max_quat_norm_drift_;
        tm.rotational_mode = config_.rotational_mode;

        const bool any_burn_or_ext = !config_.thruster_burns.empty() || !config_.external_pulses.empty();
        const bool is_free_space = config_.central_body.mu_m3_s2 == 0.0;
        const bool torque_free = config_.thruster_burns.empty();

        tm.conservation.linear_momentum = (!any_burn_or_ext && is_free_space)
                                              ? physics::ConservationTag::ConservedCheck
                                              : physics::ConservationTag::DiagnosticOnly;
        tm.conservation.orbital_angular_momentum = (!any_burn_or_ext)
                                                       ? physics::ConservationTag::ConservedCheck
                                                       : physics::ConservationTag::DiagnosticOnly;
        tm.conservation.orbital_specific_energy = (!any_burn_or_ext)
                                                      ? physics::ConservationTag::ConservedCheck
                                                      : physics::ConservationTag::DiagnosticOnly;
        // quasi_static_inertia omits i_dot*omega and jet-damping flux: always diagnostic_only
        tm.conservation.spin_angular_momentum_inertial = (!is_qs && torque_free)
                                                             ? physics::ConservationTag::ConservedCheck
                                                             : physics::ConservationTag::DiagnosticOnly;
        tm.conservation.rotational_kinetic_energy = (!is_qs && torque_free)
                                                        ? physics::ConservationTag::ConservedCheck
                                                        : physics::ConservationTag::DiagnosticOnly;
        return snap;
    }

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
        const bool is_qs = (config_.rotational_mode == physics::RotationalMode::QuasiStaticInertia);
        std::size_t segment_guard = 0;
        const std::size_t max_segments =
            16 + 4 * (config_.thruster_burns.size() + config_.external_pulses.size() + assembly_.tank_count());

        while (t_s_ < target_t_s) {
            if (++segment_guard > max_segments) {
                status_ = SimStatus::MaxStepsExceeded;
                error_ = "exceeded maximum event segment splits";
                return status_;
            }

            double t_seg_end = target_t_s;
            std::vector<std::size_t> depleting_tanks;

            auto consider_event = [&](double t_ev) {
                if (t_ev > t_s_ && t_ev < t_seg_end) {
                    t_seg_end = t_ev;
                    depleting_tanks.clear();
                }
            };
            for (const auto& bw : config_.thruster_burns) {
                consider_event(bw.start_s);
                consider_event(bw.end_s);
            }
            for (const auto& ep : config_.external_pulses) {
                consider_event(ep.start_s);
                consider_event(ep.end_s);
            }

            const auto throttles = throttles_at(t_s_);
            const math::Vec3 ext_i = external_force_at(t_s_);

            if (is_qs) {
                const auto ms_now = assembly_.evaluate(state_.tank_masses_kg);
                const auto vw_now = physics::evaluate_variable_mass_thrusters(
                    ms_now.thrusters, throttles, state_.tank_masses_kg, state_.q_bi);
                const double tie_tol = 1e-12 * std::max(1.0, target_t_s - t_s_);
                for (std::size_t i = 0; i < vw_now.tank_mass_flows_kg_s.size(); ++i) {
                    const double flow = vw_now.tank_mass_flows_kg_s[i];
                    if (flow > 0.0 && state_.tank_masses_kg[i] > 0.0) {
                        const double t_dep = t_s_ + (state_.tank_masses_kg[i] / flow);
                        if (t_dep < t_seg_end - tie_tol) {
                            t_seg_end = std::max(t_s_, t_dep);
                            depleting_tanks.clear();
                            depleting_tanks.push_back(i);
                        } else if (std::abs(t_dep - t_seg_end) <= tie_tol && t_dep <= target_t_s + tie_tol) {
                            depleting_tanks.push_back(i);
                        }
                    }
                }
            }

            if (t_seg_end > t_s_) {
                // bounded one-sided pre-depletion backoff approximation (1 - 1e-13 relative):
                // keeps accumulated float64 tank masses >= 0 at every rk45 trial stage;
                // non-depleting states stop at t_int_end while t_s_ advances to t_seg_end
                const double t_int_end = depleting_tanks.empty()
                                             ? t_seg_end
                                             : (t_s_ + (t_seg_end - t_s_) * (1.0 - 1e-13));
                if (t_int_end > t_s_) {
                    const auto seg_status = integrate_smooth_segment(t_s_, t_int_end, throttles, ext_i, is_qs);
                    if (seg_status != SimStatus::Running) {
                        status_ = seg_status;
                        return status_;
                    }
                }
                t_s_ = t_seg_end;
            }

            if (is_qs) {
                // one-sided event boundary: mark depleted tanks exact zero after accepted pre-depletion segment
                for (std::size_t idx : depleting_tanks) {
                    state_.tank_masses_kg[idx] = 0.0;
                    tank_depleted_[idx] = true;
                }
                for (double m : state_.tank_masses_kg) {
                    if (m < 0.0) {
                        status_ = SimStatus::NumericalError;
                        error_ = "negative tank mass escaped depletion boundary";
                        return status_;
                    }
                }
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
    const cad::SpacecraftAssembly& assembly_;
    RigidBodyScenarioConfig config_;
    cad::AssemblyMassState mass_state_{};
    math::Mat3 inertia_inv_ = math::Mat3::zero();
    double t_s_ = 0.0;
    physics::AugmentedState state_{};
    double rk45_h_hint_ = 0.5;
    double max_quat_norm_drift_ = 0.0;
    std::size_t accepted_steps_ = 0;
    std::size_t rejected_steps_ = 0;
    std::vector<bool> tank_depleted_{};
    SimStatus status_ = SimStatus::Ready;
    std::string error_{};

    static std::vector<double> authoritative_max_thrusts(const cad::AssemblyMassState& ms) {
        std::vector<double> out;
        out.reserve(ms.thrusters.size());
        for (const auto& rt : ms.thrusters) {
            out.push_back(rt.max_thrust_vac_n);
        }
        return out;
    }

    std::vector<double> throttles_at(double t) const {
        std::vector<double> thr(assembly_.thruster_count(), 0.0);
        for (const auto& bw : config_.thruster_burns) {
            if (t >= bw.start_s && t < bw.end_s) {
                thr[bw.thruster_index] = bw.throttle;
            }
        }
        return thr;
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
                                       const std::vector<double>& throttles,
                                       const math::Vec3& ext_i,
                                       bool is_qs) {
        physics::RigidBodyRk45Config run_cfg = config_.rk45;
        if (is_qs) {
            run_cfg.enforce_non_negative_tanks = true;
        }

        // capture active tanks for this smooth segment (pre-depletion one-sided rule)
        std::vector<bool> active_tank_snapshot(tank_depleted_.size(), true);
        for (std::size_t i = 0; i < tank_depleted_.size(); ++i) {
            active_tank_snapshot[i] = !tank_depleted_[i];
        }

        bool hit_impact = false;
        auto rhs = [&](double /*t*/, const physics::AugmentedState& y, physics::AugmentedState& dy) -> bool {
            if (!y.is_finite() || y.q_bi.norm() < run_cfg.quat_min_norm) {
                return false;
            }
            if (is_qs && !y.has_non_negative_tanks()) {
                return false;
            }
            const auto grav = physics::point_mass_gravity(config_.central_body, y.r_cm_i);
            if (!grav.ok) {
                if (config_.central_body.mu_m3_s2 > 0.0 && y.r_cm_i.is_finite() &&
                    y.r_cm_i.norm() <= config_.central_body.min_radius_m) {
                    hit_impact = true;
                }
                return false;
            }

            if (!is_qs) {
                physics::BodyWrenchResult wrench;
                try {
                    wrench = physics::evaluate_body_thrusters(
                        mass_state_.thrusters, authoritative_max_thrusts(mass_state_),
                        throttles, y.q_bi.normalized());
                } catch (const std::exception&) {
                    return false;
                }
                const math::Vec3 accel_i =
                    grav.acceleration_m_s2 + (wrench.net_force_i_n + ext_i) / mass_state_.total_mass_kg;
                const math::Vec3 omega_dot = physics::rigid_body_omega_dot(
                    mass_state_.inertia_cm_kg_m2, inertia_inv_, y.omega_b, wrench.net_torque_b_n_m);
                if (!accel_i.is_finite() || !omega_dot.is_finite()) {
                    return false;
                }
                dy = physics::AugmentedState::zero_like(y);
                dy.r_cm_i = y.v_cm_i;
                dy.v_cm_i = accel_i;
                dy.q_bi = y.q_bi.normalized().derivative_from_body_omega(y.omega_b);
                dy.omega_b = omega_dot;
                return dy.is_finite();
            }

            // quasi_static_inertia: recompute full assembly mass properties at every trial stage
            cad::AssemblyMassState stage_ms;
            math::Mat3 stage_i_inv = math::Mat3::zero();
            physics::VariableMassWrenchResult vw;
            try {
                stage_ms = assembly_.evaluate(y.tank_masses_kg);
                if (!std::isfinite(stage_ms.total_mass_kg) || stage_ms.total_mass_kg <= 0.0 ||
                    !physics::validate_rigid_inertia(stage_ms.inertia_cm_kg_m2, stage_i_inv)) {
                    return false;
                }
                // keep segment flow constant across pre-depletion endpoint via segment-active mask
                std::vector<double> eval_masses = y.tank_masses_kg;
                for (std::size_t i = 0; i < eval_masses.size(); ++i) {
                    if (!active_tank_snapshot[i]) {
                        eval_masses[i] = 0.0;
                    } else if (eval_masses[i] == 0.0) {
                        // one-sided left limit at exact depletion endpoint
                        eval_masses[i] = std::numeric_limits<double>::min();
                    }
                }
                vw = physics::evaluate_variable_mass_thrusters(
                    stage_ms.thrusters, throttles, eval_masses, y.q_bi.normalized());
            } catch (const std::exception&) {
                return false;
            }

            const math::Vec3 accel_i =
                grav.acceleration_m_s2 + (vw.net_force_i_n + ext_i) / stage_ms.total_mass_kg;
            // approximate euler form: omits i_dot*omega and ejected angular-momentum flux
            const math::Vec3 omega_dot = physics::rigid_body_omega_dot(
                stage_ms.inertia_cm_kg_m2, stage_i_inv, y.omega_b, vw.net_torque_b_n_m);
            if (!accel_i.is_finite() || !omega_dot.is_finite()) {
                return false;
            }

            dy = physics::AugmentedState::zero_like(y);
            dy.r_cm_i = y.v_cm_i;
            dy.v_cm_i = accel_i;
            dy.q_bi = y.q_bi.normalized().derivative_from_body_omega(y.omega_b);
            dy.omega_b = omega_dot;
            for (std::size_t i = 0; i < vw.tank_mass_flows_kg_s.size(); ++i) {
                dy.tank_masses_kg[i] = -vw.tank_mass_flows_kg_s[i];
            }
            return dy.is_finite();
        };

        const auto res = physics::rigid_body_rk45_integrate(
            t0, t1, state_, run_cfg, rhs, rk45_h_hint_);
        accepted_steps_ += res.accepted_steps;
        rejected_steps_ += res.rejected_steps;
        if (res.max_quat_norm_drift > max_quat_norm_drift_) {
            max_quat_norm_drift_ = res.max_quat_norm_drift;
        }
        if (res.status != physics::IntegratorStatus::Ok) {
            if (res.status == physics::IntegratorStatus::StepSizeUnderflow) {
                error_ = "rigid-body rk45 step size underflow";
                return SimStatus::StepSizeUnderflow;
            }
            if (res.status == physics::IntegratorStatus::MaxStepsExceeded) {
                error_ = "rigid-body rk45 exceeded max_total_steps";
                return SimStatus::MaxStepsExceeded;
            }
            if (hit_impact) {
                error_ = "central body impact or gravity singularity";
                return SimStatus::ImpactOrSingularity;
            }
            error_ = "rigid-body rhs evaluation failed or produced non-finite state";
            return SimStatus::NumericalError;
        }

        state_ = res.state;
        t_s_ = t1;
        rk45_h_hint_ = res.next_h_s;
        return SimStatus::Running;
    }
};

} // namespace warpcad::simulation
