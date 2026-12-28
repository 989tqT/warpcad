#pragma once

#include "cad/assembly/spacecraft_assembly.hpp"
#include "physics/dynamics/rigid_body_state.hpp"
#include "physics/gravity/point_mass_gravity.hpp"
#include "physics/integrators/rigid_body_rk45.hpp"
#include "physics/propulsion/body_thruster.hpp"
#include "simulation/scenario.hpp"
#include "simulation/simulation_state.hpp"

#include <cmath>
#include <cstddef>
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
    math::Vec3 initial_r_cm_i_m{};
    math::Vec3 initial_v_cm_i_m_s{};
    math::Quat initial_q_bi = math::Quat::identity();
    math::Vec3 initial_omega_b_rad_s{};
    std::vector<double> initial_tank_masses_kg{};  // held fixed in phase 2c constant-mass mode
    std::vector<double> thruster_max_thrust_vac_n{};  // ordered to match assembly thrusters
    std::vector<ThrusterBurnWindow> thruster_burns{};
    std::vector<ExternalForcePulse> external_pulses{};
    physics::RigidBodyRk45Config rk45{};
};

// immutable coupled 6-dof snapshot exposed to cli/gui/visualization consumers
struct RigidBodySnapshot {
    SimStatus status = SimStatus::Ready;
    bool constant_mass_thrust_approx = false;  // true when scenario uses non-zero thruster burns in 2c
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
    physics::RigidBodyTelemetry telemetry{};
    cad::StructuralDatumState structural_datum{};
    math::Vec3 net_force_b_n{};
    math::Vec3 net_force_i_n{};
    math::Vec3 net_torque_b_n_m{};
    math::Vec3 angular_accel_b_rad_s2{};
    math::Vec3 com_in_s_m{};
    std::string error{};
};

// coupled constant-inertia 6-dof runner (phase 2c)
// tank masses remain fixed; propellant depletion and quasi_static_inertia are deferred to phase 2d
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
        if (config_.thruster_max_thrust_vac_n.size() != assembly_.thruster_count()) {
            throw std::invalid_argument("thruster_max_thrust_vac_n size must match assembly thruster count");
        }
        for (double f : config_.thruster_max_thrust_vac_n) {
            if (!std::isfinite(f) || f < 0.0) {
                throw std::domain_error("thruster max thrust must be finite and non-negative");
            }
        }
        for (const auto& bw : config_.thruster_burns) {
            bw.validate(assembly_.thruster_count());
        }
        for (const auto& ep : config_.external_pulses) {
            ep.validate();
        }

        // evaluate fixed assembly mass properties once for constant-inertia mode
        mass_state_ = assembly_.evaluate(config_.initial_tank_masses_kg);
        if (!std::isfinite(mass_state_.total_mass_kg) || mass_state_.total_mass_kg <= 0.0) {
            throw std::domain_error("assembly total mass must be finite and positive");
        }
        if (!physics::validate_rigid_inertia(mass_state_.inertia_cm_kg_m2, inertia_inv_)) {
            throw std::domain_error("assembly inertia tensor is not symmetric positive-definite");
        }

        t_s_ = 0.0;
        state_.r_cm_i = config_.initial_r_cm_i_m;
        state_.v_cm_i = config_.initial_v_cm_i_m_s;
        state_.q_bi = config_.initial_q_bi.normalized();
        state_.omega_b = config_.initial_omega_b_rad_s;
        state_.tank_masses_kg = config_.initial_tank_masses_kg;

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
        snap.constant_mass_thrust_approx = !config_.thruster_burns.empty();
        snap.accepted_steps = accepted_steps_;
        snap.rejected_steps = rejected_steps_;
        snap.error = error_;
        snap.com_in_s_m = mass_state_.com_in_s_m;

        const auto throttles = throttles_at(t_s_);
        const auto wrench = physics::evaluate_body_thrusters(
            mass_state_.thrusters, config_.thruster_max_thrust_vac_n, throttles, state_.q_bi);
        const math::Vec3 ext_i = external_force_at(t_s_);
        snap.net_force_b_n = wrench.net_force_b_n;
        snap.net_force_i_n = wrench.net_force_i_n + ext_i;
        snap.net_torque_b_n_m = wrench.net_torque_b_n_m;
        snap.angular_accel_b_rad_s2 = physics::rigid_body_omega_dot(
            mass_state_.inertia_cm_kg_m2, inertia_inv_, state_.omega_b, wrench.net_torque_b_n_m);
        snap.structural_datum = cad::reconstruct_structural_datum(
            state_.r_cm_i, state_.v_cm_i, state_.q_bi, state_.omega_b, mass_state_.com_in_s_m);

        auto& tm = snap.telemetry;
        tm.time_s = t_s_;
        tm.state = state_;
        tm.total_mass_kg = mass_state_.total_mass_kg;
        tm.spin_angular_momentum_i = physics::spin_angular_momentum_inertial(
            state_.q_bi, mass_state_.inertia_cm_kg_m2, state_.omega_b);
        tm.rotational_kinetic_energy_j = physics::rotational_kinetic_energy_j(
            mass_state_.inertia_cm_kg_m2, state_.omega_b);
        const math::Vec3 p_i = state_.v_cm_i * mass_state_.total_mass_kg;
        tm.orbital_angular_momentum_i = state_.r_cm_i.cross(p_i);

        const double v2 = state_.v_cm_i.norm_sq();
        const double r = state_.r_cm_i.norm();
        const double pot = (config_.central_body.mu_m3_s2 > 0.0 && r > 0.0)
                               ? (-config_.central_body.mu_m3_s2 / r)
                               : 0.0;
        tm.orbital_specific_energy_j_kg = 0.5 * v2 + pot;
        tm.max_quat_norm_drift = max_quat_norm_drift_;
        tm.rotational_mode = physics::RotationalMode::ConstantInertia;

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
        tm.conservation.spin_angular_momentum_inertial = torque_free
                                                             ? physics::ConservationTag::ConservedCheck
                                                             : physics::ConservationTag::DiagnosticOnly;
        tm.conservation.rotational_kinetic_energy = torque_free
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
        std::size_t segment_guard = 0;
        const std::size_t max_segments =
            16 + 4 * (config_.thruster_burns.size() + config_.external_pulses.size());

        while (t_s_ < target_t_s) {
            if (++segment_guard > max_segments) {
                status_ = SimStatus::MaxStepsExceeded;
                error_ = "exceeded maximum event segment splits";
                return status_;
            }

            double t_seg_end = target_t_s;
            auto consider_event = [&](double t_ev) {
                if (t_ev > t_s_ && t_ev < t_seg_end) {
                    t_seg_end = t_ev;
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

            if (t_seg_end > t_s_) {
                const auto seg_status = integrate_smooth_segment(t_s_, t_seg_end, throttles, ext_i);
                if (seg_status != SimStatus::Running) {
                    status_ = seg_status;
                    return status_;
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
    SimStatus status_ = SimStatus::Ready;
    std::string error_{};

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
                                       const math::Vec3& ext_i) {
        bool hit_impact = false;
        auto rhs = [&](double /*t*/, const physics::AugmentedState& y, physics::AugmentedState& dy) -> bool {
            if (!y.is_finite() || y.q_bi.norm() < config_.rk45.quat_min_norm) {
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

            physics::BodyWrenchResult wrench;
            try {
                wrench = physics::evaluate_body_thrusters(
                    mass_state_.thrusters, config_.thruster_max_thrust_vac_n,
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
            // tank_masses_kg derivatives remain zero in phase 2c constant-mass mode
            return dy.is_finite();
        };

        const auto res = physics::rigid_body_rk45_integrate(
            t0, t1, state_, config_.rk45, rhs, rk45_h_hint_);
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
