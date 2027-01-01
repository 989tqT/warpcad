#pragma once

#include "cad/assembly/spacecraft_assembly.hpp"
#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "core/math/vec3.hpp"
#include "physics/actuators/pd_attitude_controller.hpp"
#include "physics/actuators/rcs_allocator.hpp"
#include "physics/actuators/reaction_wheel.hpp"
#include "physics/dynamics/actuated_rigid_body_state.hpp"
#include "physics/dynamics/control_volume_rotational.hpp"
#include "physics/dynamics/rigid_body_state.hpp"
#include "physics/dynamics/translational_state.hpp"
#include "physics/gravity/point_mass_gravity.hpp"
#include "physics/perturbations/atmospheric_drag.hpp"
#include "physics/perturbations/gravity_gradient.hpp"
#include "physics/perturbations/solar_radiation_pressure.hpp"
#include "physics/propulsion/body_thruster.hpp"
#include "simulation/rigid_body_runner.hpp"
#include "simulation/scenario.hpp"
#include "simulation/simulation_state.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace warpcad::simulation {

enum class ActuatedRotationalMode {
    ConstantInertia,
    ControlVolumeVariableMass,
};

enum class AttitudeControlMode {
    None,
    PdToReactionWheels,
    PdToRcs,
    PdExternalIdeal,
};

struct ThrusterNozzleConfig {
    std::size_t thruster_index = 0;
    bool has_exit_pos_override = false;
    math::Vec3 exit_pos_in_s_m{};
    bool has_exit_axis_override = false;
    math::Vec3 exit_axis_in_s{};
    double exit_radius_m = 0.0; // 0 marks point-exit approx
};

struct RcsThrusterNozzleConfig {
    std::size_t rcs_index = 0;
    bool has_exit_pos_override = false;
    math::Vec3 exit_pos_in_s_m{};
    bool has_exit_axis_override = false;
    math::Vec3 exit_axis_in_s{};
    double exit_radius_m = 0.0; // 0 marks point-exit approx
};

struct ActuatedDragConfig {
    physics::ExponentialAtmosphereConfig atmosphere{};
    math::Vec3 planet_position_i_m{};
    math::Vec3 planet_velocity_i_m_s{};
    double cd = 0.0;
    double area_m2 = 0.0;
    math::Vec3 r_cp_in_s_m{};
};

struct ActuatedSrpConfig {
    bool enabled = false;
    math::Vec3 sun_position_i_m{};
    double reflectivity_cr = 1.0;
    double area_m2 = 0.0;
    std::vector<physics::OccultingBodySpec> occulting_bodies{};
};

struct ActuatedGravityGradientConfig {
    bool enabled = false;
    std::string body_id = "earth";
    double mu_m3_s2 = 0.0;
    double min_radius_m = 0.0;
    math::Vec3 body_position_i_m{};
};

struct ActuatedPdConfig {
    physics::PdAttitudeConfig gains{};
    math::Quat q_des_bi = math::Quat::identity();
    math::Vec3 omega_des_rad_s{};
    physics::DesiredRateFrame omega_des_frame = physics::DesiredRateFrame::BodyFcm;
};

struct ActuatedRk45Config {
    double rtol = 1e-10;
    double atol_pos_m = 1e-6;
    double atol_vel_m_s = 1e-9;
    double atol_quat = 1e-12;
    double atol_omega_rad_s = 1e-12;
    double atol_mass_kg = 1e-12;
    double atol_wheel_n_m_s = 1e-12;
    double h_initial_s = 0.5;
    double h_min_s = 1e-9;
    double h_max_s = 60.0;
    double quat_min_norm = 1e-12;
    bool enforce_non_negative_tanks = true;
    bool enforce_wheel_bounds = true;
    std::size_t max_rejected_per_step = 64;
    std::size_t max_total_steps = 1000000;

    bool is_valid() const {
        return std::isfinite(rtol) && rtol > 0.0 &&
               std::isfinite(atol_pos_m) && atol_pos_m > 0.0 &&
               std::isfinite(atol_vel_m_s) && atol_vel_m_s > 0.0 &&
               std::isfinite(atol_quat) && atol_quat > 0.0 &&
               std::isfinite(atol_omega_rad_s) && atol_omega_rad_s > 0.0 &&
               std::isfinite(atol_mass_kg) && atol_mass_kg > 0.0 &&
               std::isfinite(atol_wheel_n_m_s) && atol_wheel_n_m_s > 0.0 &&
               std::isfinite(h_initial_s) && h_initial_s > 0.0 &&
               std::isfinite(h_min_s) && h_min_s > 0.0 &&
               std::isfinite(h_max_s) && h_max_s >= h_min_s &&
               std::isfinite(quat_min_norm) && quat_min_norm > 0.0 && quat_min_norm < 0.5 &&
               max_rejected_per_step > 0 && max_total_steps > 0;
    }

    double atol_for(std::size_t idx, std::size_t tank_count) const {
        if (idx < 3) return atol_pos_m;
        if (idx < 6) return atol_vel_m_s;
        if (idx < 10) return atol_quat;
        if (idx < 13) return atol_omega_rad_s;
        if (idx < 13 + tank_count) return atol_mass_kg;
        return atol_wheel_n_m_s;
    }
};

struct Actuated6DofConfig {
    physics::CentralBody central_body = physics::vacuum_zero_gravity();
    ActuatedRotationalMode rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
    math::Vec3 initial_r_cm_i_m{};
    math::Vec3 initial_v_cm_i_m_s{};
    math::Quat initial_q_bi = math::Quat::identity();
    math::Vec3 initial_omega_b_rad_s{};
    std::vector<double> initial_tank_masses_kg{};
    // node id owning each tank index in assembly tank order; required for variable-mass flow
    std::vector<std::string> tank_node_ids{};
    std::vector<ThrusterBurnWindow> thruster_burns{};
    std::vector<ThrusterNozzleConfig> thruster_nozzles{};
    std::vector<ExternalForcePulse> external_pulses{};
    math::Vec3 external_torque_b_n_m{};
    std::vector<physics::ReactionWheelSpec> reaction_wheels{};
    std::vector<double> initial_wheel_momenta_n_m_s{};
    // used when attitude_mode == none
    std::vector<double> open_loop_wheel_torques_n_m{};
    AttitudeControlMode attitude_mode = AttitudeControlMode::None;
    ActuatedPdConfig pd_controller{};
    std::vector<physics::RcsThrusterSpec> rcs_thrusters{};
    std::vector<RcsThrusterNozzleConfig> rcs_nozzles{};
    // used when attitude_mode == none
    math::Vec3 open_loop_rcs_torque_b_n_m{};
    ActuatedDragConfig drag{};
    ActuatedSrpConfig srp{};
    ActuatedGravityGradientConfig gravity_gradient{};
    ActuatedRk45Config rk45{};
};

struct ActuatedConservationStatus {
    physics::ConservationTag linear_momentum = physics::ConservationTag::DiagnosticOnly;
    physics::ConservationTag orbital_angular_momentum = physics::ConservationTag::DiagnosticOnly;
    physics::ConservationTag spin_angular_momentum_i = physics::ConservationTag::DiagnosticOnly;
    physics::ConservationTag rotational_kinetic_energy = physics::ConservationTag::DiagnosticOnly;
    physics::ConservationTag orbital_specific_energy = physics::ConservationTag::DiagnosticOnly;
    physics::ConservationTag total_mechanical_energy = physics::ConservationTag::DiagnosticOnly;
};

struct Actuated6DofSnapshot {
    SimStatus status = SimStatus::Ready;
    double time_s = 0.0;
    double last_accepted_time_s = 0.0;
    bool derived_telemetry_valid = false;
    ActuatedRotationalMode rotational_mode = ActuatedRotationalMode::ControlVolumeVariableMass;
    std::string_view rotational_flow_model = "quasi_steady_no_internal_swirl";
    std::string_view shadow_model = "cylindrical_umbra";
    std::string nozzle_model = "none";
    bool has_active_outflow = false;
    bool uses_point_exit_approx = false;
    bool rwa_torque_saturated = false;
    bool rwa_momentum_saturated = false;
    bool rwa_allocation_saturated = false;
    bool rcs_saturated = false;
    bool pd_saturated = false;
    bool drag_active = false;
    bool srp_in_shadow = false;
    std::string occulted_by_id{};
    std::string impact_body_id{};
    physics::ActuatedRigidBodyState state{};
    double total_mass_kg = 0.0;
    cad::StructuralDatumState structural_datum{};
    math::Vec3 com_in_s_m{};
    math::Vec3 com_dot_in_s_m_s{};
    math::Mat3 inertia_cm_kg_m2 = math::Mat3::zero();
    math::Mat3 i_dot_cm_b_kg_m2_s = math::Mat3::zero();
    math::Vec3 wheel_momentum_b_n_m_s{};
    math::Vec3 tau_thrust_b_n_m{};
    math::Vec3 tau_rw_b_n_m{};
    math::Vec3 tau_rcs_b_n_m{};
    math::Vec3 tau_pd_b_n_m{};
    math::Vec3 tau_drag_b_n_m{};
    math::Vec3 tau_gg_b_n_m{};
    math::Vec3 tau_ext_b_n_m{};
    math::Vec3 rwa_residual_torque_b_n_m{};
    math::Vec3 rcs_residual_torque_b_n_m{};
    math::Vec3 net_force_b_n{};
    math::Vec3 net_force_i_n{};
    math::Vec3 net_accel_i_m_s2{};
    math::Vec3 omega_dot_b_rad_s2{};
    math::Vec3 linear_momentum_i_kg_m_s{};
    math::Vec3 orbital_angular_momentum_i{};
    math::Vec3 spin_angular_momentum_i{};
    math::Vec3 bus_spin_angular_momentum_i{};
    // bus-only rotational kinetic energy (excludes rotor spin ke; reaction wheel spec lacks rotor inertia)
    double rotational_kinetic_energy_j = 0.0;
    double orbital_specific_energy_j_kg = 0.0;
    // orbital + bus rotational energy (excludes wheel rotor spin kinetic energy)
    double total_mechanical_energy_j = 0.0;
    double max_quat_norm_drift = 0.0;
    std::vector<bool> tank_depleted{};
    ActuatedConservationStatus conservation{};
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
    std::string error{};
};

// analytical body-frame inertia-rate tensor about instantaneous com in f_cm (kg*m^2/s)
// derives d(i_cm_b)/dt from parallel-axis theorem without finite differences
// i_dot_cm_b = sum_k [ r_k * i_dot_k_l * r_k^t + m_dot_k * s(d_k) + m_k * b(d_k, r_dot_k_s) ]
// where d_k = r_k_s - com_in_s, s(d) = (d.d)*e3 - d*d^t, b(a,b) = 2*(a.b)*e3 - a*b^t - b*a^t
// note: sum_all m_j * b(d_j, -com_dot_s) == 0 identically since sum_all m_j * d_j == 0
// caller supplies tank_transforms_s_from_local matching assembly tank index order
inline math::Mat3 compute_assembly_inertia_rate_cm_b(
    const cad::SpacecraftAssembly& assembly,
    const std::vector<math::RigidTransform>& tank_transforms_s_from_local,
    const std::vector<double>& tank_masses_kg,
    const std::vector<double>& tank_mass_dot_kg_s,
    const cad::AssemblyMassState& mass_state) {
    const std::size_t nt = assembly.tank_count();
    if (tank_transforms_s_from_local.size() != nt ||
        tank_masses_kg.size() != nt ||
        tank_mass_dot_kg_s.size() != nt) {
        throw std::invalid_argument("tank array size mismatch in analytical inertia rate");
    }
    if (!mass_state.com_in_s_m.is_finite()) {
        throw std::domain_error("non-finite com_in_s_m in analytical inertia rate");
    }

    const math::Mat3 eye = math::Mat3::identity();
    math::Mat3 i_dot = math::Mat3::zero();

    for (std::size_t k = 0; k < nt; ++k) {
        const cad::TankSpec& spec = assembly.tank_spec_at(k);
        const double m_k = tank_masses_kg[k];
        const double m_dot_k = tank_mass_dot_kg_s[k];
        if (!std::isfinite(m_k) || m_k < 0.0 || m_k > spec.full_propellant_mass_kg ||
            !std::isfinite(m_dot_k)) {
            throw std::domain_error("invalid tank mass or flow rate in analytical inertia rate");
        }
        if (m_k == 0.0 && m_dot_k == 0.0) {
            continue;
        }

        const auto& xf = tank_transforms_s_from_local[k];
        if (!xf.translation.is_finite() || !xf.rotation.is_unit(1e-9)) {
            throw std::domain_error("invalid tank transform in analytical inertia rate");
        }

        const double r2 = spec.radius_m * spec.radius_m;
        const double l_m = spec.length_m;
        const double m_full = spec.full_propellant_mass_kg;

        math::Vec3 r_k_local{};
        math::Vec3 r_dot_k_local{};
        math::Mat3 i_dot_k_local = math::Mat3::zero();

        switch (spec.distribution) {
            case cad::TankDistributionModel::FixedCentroidLumped: {
                const double i_xx_rate = (3.0 * r2 + l_m * l_m) / 12.0;
                const double i_zz_rate = 0.5 * r2;
                i_dot_k_local = math::Mat3::diagonal(
                    m_dot_k * i_xx_rate, m_dot_k * i_xx_rate, m_dot_k * i_zz_rate);
                break;
            }
            case cad::TankDistributionModel::AxialSettled: {
                const double h_k = (m_k / m_full) * l_m;
                r_k_local = {0.0, 0.0, -0.5 * l_m + 0.5 * h_k};
                r_dot_k_local = {0.0, 0.0, (l_m / (2.0 * m_full)) * m_dot_k};
                // d/dt (m * h^2 / 12) = m_dot * h^2 / 4 since h proportional to m
                const double i_xx_rate = 0.25 * (r2 + h_k * h_k);
                const double i_zz_rate = 0.5 * r2;
                i_dot_k_local = math::Mat3::diagonal(
                    m_dot_k * i_xx_rate, m_dot_k * i_xx_rate, m_dot_k * i_zz_rate);
                break;
            }
        }

        const math::Mat3 r_mat = xf.rotation.to_mat3();
        const math::Vec3 r_k_s = xf.apply_point(r_k_local);
        const math::Vec3 r_dot_k_s = xf.apply_vector(r_dot_k_local);
        const math::Vec3 d_k = r_k_s - mass_state.com_in_s_m;

        const math::Mat3 i_dot_rot = r_mat * i_dot_k_local * r_mat.transpose();
        const math::Mat3 shift_mass = (eye * d_k.norm_sq() - math::Mat3::outer(d_k, d_k)) * m_dot_k;
        const math::Mat3 shift_vel =
            (eye * (2.0 * d_k.dot(r_dot_k_s)) -
             math::Mat3::outer(d_k, r_dot_k_s) -
             math::Mat3::outer(r_dot_k_s, d_k)) *
            m_k;

        i_dot = i_dot + i_dot_rot + shift_mass + shift_vel;
        if (!i_dot.is_finite()) {
            throw std::overflow_error("analytical inertia rate overflow");
        }
    }

    // enforce exact symmetry against 1-ulp floating-point drift
    return (i_dot + i_dot.transpose()) * 0.5;
}

// coupled phase 4 actuated 6-dof simulation runner
class Actuated6DofRunner {
public:
    Actuated6DofRunner(const cad::SpacecraftAssembly& assembly, Actuated6DofConfig config)
        : assembly_(assembly), config_(std::move(config)) {
        reset();
    }

    void reset() {
        validate_config();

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
        state_.wheel_momenta_n_m_s = config_.initial_wheel_momenta_n_m_s;

        tank_depleted_.assign(assembly_.tank_count(), false);
        for (std::size_t i = 0; i < state_.tank_masses_kg.size(); ++i) {
            tank_depleted_[i] = (state_.tank_masses_kg[i] == 0.0);
        }

        rk45_h_hint_ = config_.rk45.h_initial_s;
        max_quat_norm_drift_ = 0.0;
        accepted_steps_ = 0;
        rejected_steps_ = 0;
        conservation_ = compute_conservation_tags();
        nozzle_model_ = compute_nozzle_model_label();

        snap_ = Actuated6DofSnapshot{};
        snap_.rotational_mode = config_.rotational_mode;
        snap_.rotational_flow_model = "quasi_steady_no_internal_swirl";
        snap_.shadow_model = "cylindrical_umbra";
        snap_.nozzle_model = nozzle_model_;
        snap_.conservation = conservation_;
        snap_.tank_depleted = tank_depleted_;
        snap_.time_s = t_s_;
        snap_.last_accepted_time_s = t_s_;
        snap_.state = state_;

        EvalBundle init_eval;
        std::vector<bool> active_tanks(tank_depleted_.size(), true);
        for (std::size_t i = 0; i < tank_depleted_.size(); ++i) {
            active_tanks[i] = !tank_depleted_[i];
        }
        if (!evaluate_rhs_bundle(t_s_, state_, throttles_at(t_s_), external_force_at(t_s_),
                                 active_tanks, init_eval)) {
            snap_.status = init_eval.fail_status;
            snap_.impact_body_id = (init_eval.fail_status == SimStatus::ImpactOrSingularity)
                                       ? init_eval.impact_body_id
                                       : std::string{};
            snap_.derived_telemetry_valid = false;
            snap_.error = init_eval.error;
            status_ = snap_.status;
            return;
        }

        apply_bundle_to_snapshot(init_eval, SimStatus::Ready, {});
        status_ = SimStatus::Ready;
    }

    SimStatus status() const { return status_; }

    Actuated6DofSnapshot snapshot() const { return snap_; }

    SimStatus run_until(double target_t_s) {
        if (is_terminal_failure(status_)) {
            return status_;
        }
        if (!std::isfinite(target_t_s) || target_t_s < t_s_) {
            snap_.status = SimStatus::InvalidConfig;
            snap_.error = "target_t_s must be finite and >= current time";
            status_ = snap_.status;
            return status_;
        }
        if (target_t_s == t_s_) {
            status_ = SimStatus::Completed;
            snap_.status = SimStatus::Completed;
            return status_;
        }

        status_ = SimStatus::Running;
        const bool is_cv = (config_.rotational_mode == ActuatedRotationalMode::ControlVolumeVariableMass);
        std::size_t segment_guard = 0;
        const std::size_t max_segments =
            64 + 8 * (config_.thruster_burns.size() + config_.external_pulses.size() +
                      assembly_.tank_count() + config_.reaction_wheels.size());

        while (t_s_ < target_t_s) {
            if (++segment_guard > max_segments) {
                fail_and_sync(SimStatus::MaxStepsExceeded, {}, "exceeded maximum event segment splits");
                return status_;
            }

            double t_seg_end = target_t_s;
            std::vector<std::size_t> depleting_tanks;
            std::vector<std::size_t> sat_high_wheels;
            std::vector<std::size_t> sat_low_wheels;

            auto consider_event = [&](double t_ev) {
                if (t_ev > t_s_ && t_ev < t_seg_end) {
                    t_seg_end = t_ev;
                    depleting_tanks.clear();
                    sat_high_wheels.clear();
                    sat_low_wheels.clear();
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
            std::vector<bool> active_tanks(tank_depleted_.size(), true);
            for (std::size_t i = 0; i < tank_depleted_.size(); ++i) {
                active_tanks[i] = !tank_depleted_[i];
            }

            EvalBundle start_eval;
            if (!evaluate_rhs_bundle(t_s_, state_, throttles, ext_i, active_tanks, start_eval)) {
                fail_and_sync(start_eval.fail_status, start_eval.impact_body_id, start_eval.error);
                return status_;
            }

            const double tie_tol = 1e-12 * std::max(1.0, target_t_s - t_s_);

            if (is_cv) {
                for (std::size_t i = 0; i < start_eval.dy.tank_masses_kg.size(); ++i) {
                    const double m_dot = start_eval.dy.tank_masses_kg[i];
                    if (m_dot < 0.0 && state_.tank_masses_kg[i] > 0.0) {
                        const double t_dep = t_s_ + (state_.tank_masses_kg[i] / (-m_dot));
                        if (t_dep < t_seg_end - tie_tol) {
                            t_seg_end = std::max(t_s_, t_dep);
                            depleting_tanks.clear();
                            sat_high_wheels.clear();
                            sat_low_wheels.clear();
                            depleting_tanks.push_back(i);
                        } else if (std::abs(t_dep - t_seg_end) <= tie_tol &&
                                   t_dep <= target_t_s + tie_tol) {
                            depleting_tanks.push_back(i);
                        }
                    }
                }
            }

            for (std::size_t w = 0; w < config_.reaction_wheels.size(); ++w) {
                const auto& ws = config_.reaction_wheels[w];
                const double h_dot = start_eval.dy.wheel_momenta_n_m_s[w];
                const double hw = state_.wheel_momenta_n_m_s[w];
                if (h_dot > 0.0 && hw < ws.h_max_n_m_s) {
                    const double t_sat = t_s_ + (ws.h_max_n_m_s - hw) / h_dot;
                    if (t_sat < t_seg_end - tie_tol) {
                        t_seg_end = std::max(t_s_, t_sat);
                        depleting_tanks.clear();
                        sat_high_wheels.clear();
                        sat_low_wheels.clear();
                        sat_high_wheels.push_back(w);
                    } else if (std::abs(t_sat - t_seg_end) <= tie_tol &&
                               t_sat <= target_t_s + tie_tol) {
                        sat_high_wheels.push_back(w);
                    }
                } else if (h_dot < 0.0 && hw > ws.h_min_n_m_s) {
                    const double t_sat = t_s_ + (hw - ws.h_min_n_m_s) / (-h_dot);
                    if (t_sat < t_seg_end - tie_tol) {
                        t_seg_end = std::max(t_s_, t_sat);
                        depleting_tanks.clear();
                        sat_high_wheels.clear();
                        sat_low_wheels.clear();
                        sat_low_wheels.push_back(w);
                    } else if (std::abs(t_sat - t_seg_end) <= tie_tol &&
                               t_sat <= target_t_s + tie_tol) {
                        sat_low_wheels.push_back(w);
                    }
                }
            }

            const bool has_bound_event =
                !depleting_tanks.empty() || !sat_high_wheels.empty() || !sat_low_wheels.empty();
            const bool sub_ulp_event = has_bound_event && (t_seg_end == t_s_);
            bool stopped_early_at_bound = false;
            double t_int_end = t_seg_end;

            if (t_seg_end > t_s_) {
                // bounded one-sided pre-boundary backoff preserves trial-stage domain invariants
                t_int_end =
                    has_bound_event ? (t_s_ + (t_seg_end - t_s_) * (1.0 - 1e-13)) : t_seg_end;
                if (t_int_end > t_s_) {
                    const SimStatus seg_status = integrate_smooth_segment(
                        t_s_, t_int_end, throttles, ext_i, active_tanks, stopped_early_at_bound);
                    if (seg_status != SimStatus::Running) {
                        return status_;
                    }
                }
            }

            if (!stopped_early_at_bound && (t_seg_end > t_s_ || sub_ulp_event)) {
                bool snapped_any = false;
                // snap when actual state reached boundary within tolerance or dt < 0.5 ulp(t_s)
                // prevents momentum/mass jumps when time-varying torque/flow changed over segment
                if (is_cv) {
                    for (std::size_t idx : depleting_tanks) {
                        const double m_scale = std::max(1e-30, config_.initial_tank_masses_kg[idx]);
                        if (sub_ulp_event || state_.tank_masses_kg[idx] <= 1e-11 * m_scale) {
                            state_.tank_masses_kg[idx] = 0.0;
                            tank_depleted_[idx] = true;
                            snapped_any = true;
                        }
                    }
                }
                for (std::size_t w : sat_high_wheels) {
                    const auto& ws = config_.reaction_wheels[w];
                    const double h_scale = std::max(
                        {1e-30, std::abs(ws.h_min_n_m_s), std::abs(ws.h_max_n_m_s)});
                    if (sub_ulp_event ||
                        ws.h_max_n_m_s - state_.wheel_momenta_n_m_s[w] <= 1e-11 * h_scale) {
                        state_.wheel_momenta_n_m_s[w] = ws.h_max_n_m_s;
                        snapped_any = true;
                    }
                }
                for (std::size_t w : sat_low_wheels) {
                    const auto& ws = config_.reaction_wheels[w];
                    const double h_scale = std::max(
                        {1e-30, std::abs(ws.h_min_n_m_s), std::abs(ws.h_max_n_m_s)});
                    if (sub_ulp_event ||
                        state_.wheel_momenta_n_m_s[w] - ws.h_min_n_m_s <= 1e-11 * h_scale) {
                        state_.wheel_momenta_n_m_s[w] = ws.h_min_n_m_s;
                        snapped_any = true;
                    }
                }
                if (t_seg_end > t_s_) {
                    if (!has_bound_event || snapped_any || t_int_end <= t_s_) {
                        t_s_ = t_seg_end;
                    } else {
                        t_s_ = t_int_end;
                    }
                }
            }

            if (is_cv && !state_.has_non_negative_tanks()) {
                fail_and_sync(SimStatus::NumericalError, {}, "negative tank mass escaped depletion boundary");
                return status_;
            }
            if (!physics::wheels_within_bounds(config_.reaction_wheels, state_.wheel_momenta_n_m_s)) {
                fail_and_sync(SimStatus::NumericalError, {}, "wheel momentum escaped saturation boundary");
                return status_;
            }
        }

        EvalBundle final_eval;
        std::vector<bool> final_active(tank_depleted_.size(), true);
        for (std::size_t i = 0; i < tank_depleted_.size(); ++i) {
            final_active[i] = !tank_depleted_[i];
        }
        if (!evaluate_rhs_bundle(t_s_, state_, throttles_at(t_s_), external_force_at(t_s_),
                                 final_active, final_eval)) {
            fail_and_sync(final_eval.fail_status, final_eval.impact_body_id, final_eval.error);
            return status_;
        }
        apply_bundle_to_snapshot(final_eval, SimStatus::Completed, {});
        status_ = SimStatus::Completed;
        return status_;
    }

    SimStatus step(double dt_s) {
        if (!std::isfinite(dt_s) || dt_s <= 0.0) {
            snap_.status = SimStatus::InvalidConfig;
            snap_.error = "step dt_s must be finite and positive";
            status_ = snap_.status;
            return status_;
        }
        return run_until(t_s_ + dt_s);
    }

private:
    struct EvalBundle {
        bool ok = false;
        SimStatus fail_status = SimStatus::NumericalError;
        std::string impact_body_id{};
        std::string error{};
        physics::ActuatedRigidBodyState dy{};
        cad::AssemblyMassState mass_state{};
        math::Vec3 com_dot_s{};
        math::Mat3 i_dot_cm_b = math::Mat3::zero();
        math::Vec3 h_w_b{};
        math::Vec3 tau_thrust_b{};
        math::Vec3 tau_rw_b{};
        math::Vec3 tau_rcs_b{};
        math::Vec3 tau_pd_b{};
        math::Vec3 tau_drag_b{};
        math::Vec3 tau_gg_b{};
        math::Vec3 tau_ext_b{};
        math::Vec3 rwa_residual_b{};
        math::Vec3 rcs_residual_b{};
        math::Vec3 net_force_b{};
        math::Vec3 net_force_i{};
        math::Vec3 net_accel_i{};
        bool has_active_outflow = false;
        bool uses_point_exit_approx = false;
        bool rwa_torque_saturated = false;
        bool rwa_momentum_saturated = false;
        bool rwa_allocation_saturated = false;
        bool rcs_saturated = false;
        bool pd_saturated = false;
        bool drag_active = false;
        bool srp_in_shadow = false;
        std::string occulted_by_id{};
    };

    const cad::SpacecraftAssembly& assembly_;
    Actuated6DofConfig config_;
    cad::AssemblyMassState mass_state_{};
    math::Mat3 inertia_inv_ = math::Mat3::zero();
    std::vector<math::RigidTransform> tank_transforms_{};
    std::vector<ThrusterNozzleConfig> resolved_main_nozzles_{};
    std::vector<RcsThrusterNozzleConfig> resolved_rcs_nozzles_{};
    double t_s_ = 0.0;
    physics::ActuatedRigidBodyState state_{};
    double rk45_h_hint_ = 0.5;
    double max_quat_norm_drift_ = 0.0;
    std::size_t accepted_steps_ = 0;
    std::size_t rejected_steps_ = 0;
    std::vector<bool> tank_depleted_{};
    ActuatedConservationStatus conservation_{};
    std::string nozzle_model_ = "none";
    SimStatus status_ = SimStatus::Ready;
    Actuated6DofSnapshot snap_{};

    static bool is_terminal_failure(SimStatus s) {
        return s == SimStatus::ImpactOrSingularity ||
               s == SimStatus::StepSizeUnderflow ||
               s == SimStatus::MaxStepsExceeded ||
               s == SimStatus::NumericalError ||
               s == SimStatus::InvalidConfig;
    }

    static std::vector<double> authoritative_max_thrusts(const cad::AssemblyMassState& ms) {
        std::vector<double> out;
        out.reserve(ms.thrusters.size());
        for (const auto& rt : ms.thrusters) {
            out.push_back(rt.max_thrust_vac_n);
        }
        return out;
    }

    void validate_config() {
        config_.central_body.validate();
        if (!config_.rk45.is_valid()) {
            throw std::domain_error("invalid actuated rk45 configuration");
        }
        if (config_.rotational_mode != ActuatedRotationalMode::ConstantInertia &&
            config_.rotational_mode != ActuatedRotationalMode::ControlVolumeVariableMass) {
            throw std::domain_error("unknown ActuatedRotationalMode enum value");
        }
        if (config_.attitude_mode != AttitudeControlMode::None &&
            config_.attitude_mode != AttitudeControlMode::PdToReactionWheels &&
            config_.attitude_mode != AttitudeControlMode::PdToRcs &&
            config_.attitude_mode != AttitudeControlMode::PdExternalIdeal) {
            throw std::domain_error("unknown AttitudeControlMode enum value");
        }
        if (!config_.initial_r_cm_i_m.is_finite() || !config_.initial_v_cm_i_m_s.is_finite() ||
            !config_.initial_q_bi.is_unit(1e-9) || !config_.initial_omega_b_rad_s.is_finite() ||
            !config_.external_torque_b_n_m.is_finite() ||
            !config_.open_loop_rcs_torque_b_n_m.is_finite()) {
            throw std::domain_error("invalid initial actuated 6-dof state or external torque");
        }
        if (config_.initial_tank_masses_kg.size() != assembly_.tank_count()) {
            throw std::invalid_argument("initial_tank_masses_kg size mismatch");
        }
        if (config_.initial_wheel_momenta_n_m_s.size() != config_.reaction_wheels.size()) {
            throw std::invalid_argument("initial_wheel_momenta_n_m_s size mismatch");
        }
        if (!config_.open_loop_wheel_torques_n_m.empty() &&
            config_.open_loop_wheel_torques_n_m.size() != config_.reaction_wheels.size()) {
            throw std::invalid_argument("open_loop_wheel_torques_n_m size mismatch");
        }
        for (double tw : config_.open_loop_wheel_torques_n_m) {
            if (!std::isfinite(tw)) {
                throw std::domain_error("non-finite open_loop_wheel_torques_n_m");
            }
        }
        if (!config_.reaction_wheels.empty()) {
            std::vector<double> zero_cmd(config_.reaction_wheels.size(), 0.0);
            const auto rw_check = physics::aggregate_reaction_wheels(
                config_.reaction_wheels, config_.initial_wheel_momenta_n_m_s, zero_cmd);
            if (!rw_check.ok) {
                throw std::domain_error(rw_check.error);
            }
        }

        if (config_.attitude_mode == AttitudeControlMode::PdToReactionWheels &&
            config_.reaction_wheels.empty()) {
            throw std::domain_error("PdToReactionWheels requires at least one reaction wheel");
        }
        if (config_.attitude_mode == AttitudeControlMode::PdToRcs &&
            config_.rcs_thrusters.empty()) {
            throw std::domain_error("PdToRcs requires at least one rcs thruster");
        }
        if (config_.attitude_mode != AttitudeControlMode::None) {
            const auto pd_check = physics::evaluate_pd_attitude_control(
                config_.pd_controller.gains, config_.pd_controller.q_des_bi,
                config_.initial_q_bi, config_.initial_omega_b_rad_s,
                config_.pd_controller.omega_des_rad_s, config_.pd_controller.omega_des_frame);
            if (!pd_check.ok) {
                throw std::domain_error(pd_check.error);
            }
        }

        for (const auto& bw : config_.thruster_burns) {
            bw.validate(assembly_.thruster_count());
        }
        for (const auto& ep : config_.external_pulses) {
            ep.validate();
        }

        // validate optional tank node transforms for analytical i_dot_cm_b
        const bool has_main_burn = std::any_of(
            config_.thruster_burns.begin(), config_.thruster_burns.end(),
            [](const ThrusterBurnWindow& bw) { return bw.throttle > 0.0; });
        const bool has_rcs_cmd =
            (config_.attitude_mode == AttitudeControlMode::PdToRcs) ||
            (config_.attitude_mode == AttitudeControlMode::None &&
             config_.open_loop_rcs_torque_b_n_m.norm() > 0.0);

        if (!config_.tank_node_ids.empty()) {
            if (config_.tank_node_ids.size() != assembly_.tank_count()) {
                throw std::invalid_argument("tank_node_ids size must match assembly tank count");
            }
            tank_transforms_.clear();
            tank_transforms_.reserve(config_.tank_node_ids.size());
            for (const auto& nid : config_.tank_node_ids) {
                tank_transforms_.push_back(assembly_.resolved_transform_s_from_node(nid));
            }
        } else {
            tank_transforms_.clear();
            if (config_.rotational_mode == ActuatedRotationalMode::ControlVolumeVariableMass &&
                assembly_.tank_count() > 0 && (has_main_burn || has_rcs_cmd)) {
                throw std::domain_error(
                    "tank_node_ids required for ControlVolumeVariableMass with active propellant flow");
            }
        }

        if (config_.rotational_mode == ActuatedRotationalMode::ControlVolumeVariableMass) {
            const auto ms0 = assembly_.evaluate(config_.initial_tank_masses_kg);
            for (const auto& bw : config_.thruster_burns) {
                const auto& rt = ms0.thrusters[bw.thruster_index];
                if (rt.max_thrust_vac_n * bw.throttle > 0.0) {
                    if (rt.linked_tank_index == cad::ThrusterMount::kNoTank ||
                        rt.linked_tank_index >= assembly_.tank_count()) {
                        throw std::domain_error(
                            "active main thruster in ControlVolumeVariableMass must link to valid tank");
                    }
                    if (!std::isfinite(rt.isp_vac_s) || rt.isp_vac_s <= 0.0) {
                        throw std::domain_error("active main thruster requires positive finite isp_vac_s");
                    }
                }
            }
        }

        // build per-thruster nozzle configs (defaulting to point-exit approx at mount position)
        resolved_main_nozzles_.assign(assembly_.thruster_count(), ThrusterNozzleConfig{});
        for (std::size_t k = 0; k < resolved_main_nozzles_.size(); ++k) {
            resolved_main_nozzles_[k].thruster_index = k;
        }
        std::vector<bool> seen_main(assembly_.thruster_count(), false);
        for (const auto& nc : config_.thruster_nozzles) {
            if (nc.thruster_index >= assembly_.thruster_count()) {
                throw std::out_of_range("thruster_nozzles thruster_index out of range");
            }
            if (seen_main[nc.thruster_index]) {
                throw std::domain_error("duplicate thruster_nozzles entry");
            }
            if (!std::isfinite(nc.exit_radius_m) || nc.exit_radius_m < 0.0 ||
                (nc.has_exit_pos_override && !nc.exit_pos_in_s_m.is_finite()) ||
                (nc.has_exit_axis_override && (!nc.exit_axis_in_s.is_finite() || nc.exit_axis_in_s.norm() <= 1e-12))) {
                throw std::domain_error("invalid thruster nozzle configuration");
            }
            seen_main[nc.thruster_index] = true;
            resolved_main_nozzles_[nc.thruster_index] = nc;
        }

        resolved_rcs_nozzles_.assign(config_.rcs_thrusters.size(), RcsThrusterNozzleConfig{});
        for (std::size_t k = 0; k < resolved_rcs_nozzles_.size(); ++k) {
            resolved_rcs_nozzles_[k].rcs_index = k;
        }
        std::vector<bool> seen_rcs(config_.rcs_thrusters.size(), false);
        for (const auto& nc : config_.rcs_nozzles) {
            if (nc.rcs_index >= config_.rcs_thrusters.size()) {
                throw std::out_of_range("rcs_nozzles rcs_index out of range");
            }
            if (seen_rcs[nc.rcs_index]) {
                throw std::domain_error("duplicate rcs_nozzles entry");
            }
            if (!std::isfinite(nc.exit_radius_m) || nc.exit_radius_m < 0.0 ||
                (nc.has_exit_pos_override && !nc.exit_pos_in_s_m.is_finite()) ||
                (nc.has_exit_axis_override && (!nc.exit_axis_in_s.is_finite() || nc.exit_axis_in_s.norm() <= 1e-12))) {
                throw std::domain_error("invalid rcs nozzle configuration");
            }
            seen_rcs[nc.rcs_index] = true;
            resolved_rcs_nozzles_[nc.rcs_index] = nc;
        }

        if (!config_.rcs_thrusters.empty()) {
            const auto ms0 = assembly_.evaluate(config_.initial_tank_masses_kg);
            const auto rcs_check = physics::allocate_rcs_torque(
                config_.rcs_thrusters, ms0.com_in_s_m, {}, config_.initial_tank_masses_kg);
            if (!rcs_check.ok) {
                throw std::domain_error(rcs_check.error);
            }
        }
    }

    ActuatedConservationStatus compute_conservation_tags() const {
        ActuatedConservationStatus tags;
        const bool is_const = (config_.rotational_mode == ActuatedRotationalMode::ConstantInertia);
        const bool has_main_burns = std::any_of(
            config_.thruster_burns.begin(), config_.thruster_burns.end(),
            [&](const ThrusterBurnWindow& bw) {
                return bw.throttle > 0.0 &&
                       mass_state_.thrusters[bw.thruster_index].max_thrust_vac_n > 0.0;
            });
        const bool has_rcs =
            (config_.attitude_mode == AttitudeControlMode::PdToRcs) ||
            (config_.attitude_mode == AttitudeControlMode::None &&
             config_.open_loop_rcs_torque_b_n_m.norm() > 0.0);
        const bool has_ext_pulses = !config_.external_pulses.empty();
        const bool has_ext_torque = (config_.external_torque_b_n_m.norm() > 0.0);
        const bool has_drag = config_.drag.atmosphere.enabled;
        const bool has_srp = config_.srp.enabled;
        const bool has_gg = config_.gravity_gradient.enabled && config_.gravity_gradient.mu_m3_s2 > 0.0;
        const bool has_pd_ext = (config_.attitude_mode == AttitudeControlMode::PdExternalIdeal);

        const bool torque_free =
            !has_main_burns && !has_rcs && !has_ext_torque && !has_drag && !has_srp && !has_gg && !has_pd_ext;
        const bool pure_static_gravity_or_free =
            !has_main_burns && !has_rcs && !has_ext_pulses && !has_drag && !has_srp && !has_gg;

        // phase 4 sec 5 conservation matrix
        tags.linear_momentum = physics::ConservationTag::DiagnosticOnly;
        tags.rotational_kinetic_energy = physics::ConservationTag::DiagnosticOnly;
        tags.total_mechanical_energy = physics::ConservationTag::DiagnosticOnly;
        tags.spin_angular_momentum_i = (is_const && torque_free)
                                           ? physics::ConservationTag::ConservedCheck
                                           : physics::ConservationTag::DiagnosticOnly;
        tags.orbital_specific_energy = pure_static_gravity_or_free
                                           ? physics::ConservationTag::ConservedCheck
                                           : physics::ConservationTag::DiagnosticOnly;
        tags.orbital_angular_momentum = pure_static_gravity_or_free
                                            ? physics::ConservationTag::ConservedCheck
                                            : physics::ConservationTag::DiagnosticOnly;
        return tags;
    }

    std::string compute_nozzle_model_label() const {
        if (config_.rotational_mode != ActuatedRotationalMode::ControlVolumeVariableMass) {
            return "none";
        }
        bool any_point = false;
        bool any_area = false;
        for (const auto& bw : config_.thruster_burns) {
            if (bw.throttle > 0.0 && mass_state_.thrusters[bw.thruster_index].max_thrust_vac_n > 0.0) {
                if (resolved_main_nozzles_[bw.thruster_index].exit_radius_m > 0.0) {
                    any_area = true;
                } else {
                    any_point = true;
                }
            }
        }
        const bool has_rcs =
            (config_.attitude_mode == AttitudeControlMode::PdToRcs) ||
            (config_.attitude_mode == AttitudeControlMode::None &&
             config_.open_loop_rcs_torque_b_n_m.norm() > 0.0);
        if (has_rcs) {
            for (std::size_t k = 0; k < resolved_rcs_nozzles_.size(); ++k) {
                if (resolved_rcs_nozzles_[k].exit_radius_m > 0.0) {
                    any_area = true;
                } else {
                    any_point = true;
                }
            }
        }
        if (any_point && any_area) return "mixed";
        if (any_area) return "uniform_circular_finite_area";
        if (any_point) return "point_exit_approx";
        return "none";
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

    static SimStatus map_perturbation_status(physics::PerturbationStatus st) {
        if (st == physics::PerturbationStatus::ImpactOrSingularity) {
            return SimStatus::ImpactOrSingularity;
        }
        if (st == physics::PerturbationStatus::InvalidInput) {
            return SimStatus::InvalidConfig;
        }
        return SimStatus::NumericalError;
    }

    bool evaluate_rhs_bundle(double /*t*/,
                             const physics::ActuatedRigidBodyState& y,
                             const std::vector<double>& throttles,
                             const math::Vec3& ext_force_i,
                             const std::vector<bool>& active_tanks,
                             EvalBundle& out) const {
        out = EvalBundle{};
        const bool is_cv = (config_.rotational_mode == ActuatedRotationalMode::ControlVolumeVariableMass);

        if (!y.is_finite() || y.q_bi.norm() < config_.rk45.quat_min_norm) {
            out.error = "non-finite state or degenerate quaternion";
            return false;
        }
        if (is_cv && !y.has_non_negative_tanks()) {
            out.error = "negative tank mass encountered at trial stage";
            return false;
        }
        if (!physics::wheels_within_bounds(config_.reaction_wheels, y.wheel_momenta_n_m_s)) {
            out.error = "reaction wheel momentum outside [h_min, h_max] at trial stage";
            return false;
        }

        const math::Quat q_u = y.q_bi.normalized();

        // 1. central gravity
        const auto grav = physics::point_mass_gravity(config_.central_body, y.r_cm_i);
        if (!grav.ok) {
            if (config_.central_body.mu_m3_s2 > 0.0 &&
                y.r_cm_i.norm() <= config_.central_body.min_radius_m) {
                out.fail_status = SimStatus::ImpactOrSingularity;
                out.impact_body_id = "central_body";
                out.error = "central body impact or gravity singularity";
            } else {
                out.error = "central gravity evaluation failed";
            }
            return false;
        }

        // 2. assembly mass properties
        math::Mat3 i_inv = inertia_inv_;
        std::vector<double> eval_masses = y.tank_masses_kg;
        if (is_cv) {
            for (std::size_t i = 0; i < eval_masses.size(); ++i) {
                if (!active_tanks[i]) {
                    eval_masses[i] = 0.0;
                } else if (eval_masses[i] == 0.0) {
                    // one-sided left limit at exact depletion endpoint
                    eval_masses[i] = std::numeric_limits<double>::min();
                }
            }
            try {
                out.mass_state = assembly_.evaluate(y.tank_masses_kg);
            } catch (const std::exception& ex) {
                out.error = ex.what();
                return false;
            }
            if (!std::isfinite(out.mass_state.total_mass_kg) || out.mass_state.total_mass_kg <= 0.0 ||
                !physics::validate_rigid_inertia(out.mass_state.inertia_cm_kg_m2, i_inv)) {
                out.error = "invalid or ill-conditioned assembly inertia tensor";
                return false;
            }
        } else {
            out.mass_state = mass_state_;
        }

        // 3. pd attitude controller & 4. reaction wheel assembly
        std::vector<double> rw_cmds(config_.reaction_wheels.size(), 0.0);
        math::Vec3 rcs_cmd_b{};
        std::vector<double> wheel_h_dot(config_.reaction_wheels.size(), 0.0);
        if (config_.attitude_mode != AttitudeControlMode::None) {
            const auto pd_res = physics::evaluate_pd_attitude_control(
                config_.pd_controller.gains, config_.pd_controller.q_des_bi, q_u, y.omega_b,
                config_.pd_controller.omega_des_rad_s, config_.pd_controller.omega_des_frame);
            if (!pd_res.ok) {
                out.error = pd_res.error;
                return false;
            }
            out.tau_pd_b = pd_res.tau_cmd_b_n_m;
            out.pd_saturated = pd_res.saturated;
            if (config_.attitude_mode == AttitudeControlMode::PdToReactionWheels) {
                const auto rw_alloc = physics::allocate_reaction_wheel_torque(
                    config_.reaction_wheels, y.wheel_momenta_n_m_s, pd_res.tau_cmd_b_n_m);
                if (!rw_alloc.ok) {
                    out.error = rw_alloc.error;
                    return false;
                }
                out.h_w_b = rw_alloc.h_w_total_b_n_m_s;
                out.tau_rw_b = rw_alloc.tau_rw_on_sc_b_n_m;
                out.rwa_residual_b = rw_alloc.residual_torque_b_n_m;
                out.rwa_torque_saturated = rw_alloc.any_torque_saturated;
                out.rwa_momentum_saturated = rw_alloc.any_momentum_saturated;
                out.rwa_allocation_saturated = rw_alloc.allocation_saturated;
                wheel_h_dot = rw_alloc.h_dot_n_m_s_per_s;
            } else {
                if (config_.attitude_mode == AttitudeControlMode::PdToRcs) {
                    rcs_cmd_b = pd_res.tau_cmd_b_n_m;
                }
                if (!config_.reaction_wheels.empty()) {
                    const auto rw_res = physics::aggregate_reaction_wheels(
                        config_.reaction_wheels, y.wheel_momenta_n_m_s, rw_cmds);
                    if (!rw_res.ok) {
                        out.error = rw_res.error;
                        return false;
                    }
                    out.h_w_b = rw_res.h_w_total_b_n_m_s;
                    out.tau_rw_b = rw_res.tau_rw_on_sc_b_n_m;
                    out.rwa_torque_saturated = rw_res.any_torque_saturated;
                    out.rwa_momentum_saturated = rw_res.any_momentum_saturated;
                    wheel_h_dot = rw_res.h_dot_n_m_s_per_s;
                }
            }
        } else {
            if (!config_.open_loop_wheel_torques_n_m.empty()) {
                rw_cmds = config_.open_loop_wheel_torques_n_m;
            }
            rcs_cmd_b = config_.open_loop_rcs_torque_b_n_m;
            if (!config_.reaction_wheels.empty()) {
                const auto rw_res = physics::aggregate_reaction_wheels(
                    config_.reaction_wheels, y.wheel_momenta_n_m_s, rw_cmds);
                if (!rw_res.ok) {
                    out.error = rw_res.error;
                    return false;
                }
                out.h_w_b = rw_res.h_w_total_b_n_m_s;
                out.tau_rw_b = rw_res.tau_rw_on_sc_b_n_m;
                out.rwa_torque_saturated = rw_res.any_torque_saturated;
                out.rwa_momentum_saturated = rw_res.any_momentum_saturated;
                wheel_h_dot = rw_res.h_dot_n_m_s_per_s;
            }
        }

        // 5. main thrusters and nozzle exit flux specs
        std::vector<double> tank_outflow(assembly_.tank_count(), 0.0);
        std::vector<physics::NozzleExitFluxSpec> nozzles;
        math::Vec3 main_force_b{};
        math::Vec3 main_tau_b{};

        if (is_cv) {
            physics::VariableMassWrenchResult vw;
            try {
                vw = physics::evaluate_variable_mass_thrusters(
                    out.mass_state.thrusters, throttles, eval_masses, q_u);
            } catch (const std::exception& ex) {
                out.error = ex.what();
                return false;
            }
            main_force_b = vw.net_force_b_n;
            main_tau_b = vw.net_torque_b_n_m;
            tank_outflow = vw.tank_mass_flows_kg_s;

            for (std::size_t k = 0; k < out.mass_state.thrusters.size(); ++k) {
                const auto& rt = out.mass_state.thrusters[k];
                const double f_mag = rt.max_thrust_vac_n * throttles[k];
                if (f_mag <= 0.0) {
                    continue;
                }
                if (eval_masses[rt.linked_tank_index] <= 0.0) {
                    continue;
                }
                const double mdot_e = physics::mass_flow_rate_kg_s(f_mag, rt.isp_vac_s);
                const auto& nc = resolved_main_nozzles_[k];
                const math::Vec3 exit_pos =
                    nc.has_exit_pos_override ? nc.exit_pos_in_s_m : rt.position_in_s_m;
                if (nc.has_exit_axis_override) {
                    nozzles.push_back({exit_pos, nc.exit_axis_in_s, nc.exit_radius_m, mdot_e});
                } else {
                    nozzles.push_back(physics::NozzleExitFluxSpec::from_thruster_direction(
                        exit_pos, rt.force_dir_in_s, nc.exit_radius_m, mdot_e));
                }
            }
        } else {
            try {
                const auto wrench = physics::evaluate_body_thrusters(
                    out.mass_state.thrusters, authoritative_max_thrusts(out.mass_state),
                    throttles, q_u);
                main_force_b = wrench.net_force_b_n;
                main_tau_b = wrench.net_torque_b_n_m;
            } catch (const std::exception& ex) {
                out.error = ex.what();
                return false;
            }
        }

        // 6. rcs thruster group allocation
        math::Vec3 rcs_force_b{};
        math::Vec3 rcs_tau_b{};
        if (!config_.rcs_thrusters.empty() && rcs_cmd_b.norm() > 0.0) {
            const auto rcs_res = physics::allocate_rcs_torque(
                config_.rcs_thrusters, out.mass_state.com_in_s_m, rcs_cmd_b,
                is_cv ? eval_masses : config_.initial_tank_masses_kg);
            if (!rcs_res.ok) {
                out.error = rcs_res.error;
                return false;
            }
            rcs_force_b = rcs_res.total_force_b_n;
            rcs_tau_b = rcs_res.total_torque_b_n_m;
            out.rcs_residual_b = rcs_res.residual_torque_b_n_m;
            out.rcs_saturated = rcs_res.saturated;
            if (is_cv) {
                for (std::size_t i = 0; i < rcs_res.tank_mass_outflow_kg_s.size(); ++i) {
                    tank_outflow[i] += rcs_res.tank_mass_outflow_kg_s[i];
                    if (!std::isfinite(tank_outflow[i])) {
                        out.error = "tank mass outflow overflow";
                        return false;
                    }
                }
                for (std::size_t k = 0; k < rcs_res.thrusters.size(); ++k) {
                    const double mdot_e = rcs_res.thrusters[k].mass_outflow_kg_s;
                    if (mdot_e <= 0.0) {
                        continue;
                    }
                    const auto& spec = config_.rcs_thrusters[k];
                    const auto& nc = resolved_rcs_nozzles_[k];
                    const math::Vec3 exit_pos =
                        nc.has_exit_pos_override ? nc.exit_pos_in_s_m : spec.position_in_s_m;
                    if (nc.has_exit_axis_override) {
                        nozzles.push_back({exit_pos, nc.exit_axis_in_s, nc.exit_radius_m, mdot_e});
                    } else {
                        const math::Vec3 d_unit = spec.thrust_dir_in_s / spec.thrust_dir_in_s.norm();
                        nozzles.push_back(physics::NozzleExitFluxSpec::from_thruster_direction(
                            exit_pos, d_unit, nc.exit_radius_m, mdot_e));
                    }
                }
            }
        }

        // 7. environmental perturbations
        math::Vec3 drag_accel_i{};
        if (config_.drag.atmosphere.enabled) {
            physics::AtmosphericDragInput din;
            din.atmosphere = config_.drag.atmosphere;
            din.r_sc_i_m = y.r_cm_i;
            din.v_sc_i_m_s = y.v_cm_i;
            din.r_planet_i_m = config_.drag.planet_position_i_m;
            din.v_planet_i_m_s = config_.drag.planet_velocity_i_m_s;
            din.cd = config_.drag.cd;
            din.area_m2 = config_.drag.area_m2;
            din.mass_kg = out.mass_state.total_mass_kg;
            din.q_bi = q_u;
            din.r_cp_in_s_m = config_.drag.r_cp_in_s_m;
            din.com_in_s_m = out.mass_state.com_in_s_m;
            const auto dres = physics::evaluate_exponential_drag(din);
            if (!dres.ok) {
                out.fail_status = map_perturbation_status(dres.status);
                out.impact_body_id = dres.impact_body_id;
                out.error = dres.error;
                return false;
            }
            out.drag_active = dres.active;
            drag_accel_i = dres.acceleration_i_m_s2;
            out.tau_drag_b = dres.torque_b_n_m;
        }

        math::Vec3 srp_accel_i{};
        if (config_.srp.enabled) {
            physics::SrpInput sin;
            sin.enabled = true;
            sin.r_sc_i_m = y.r_cm_i;
            sin.r_sun_i_m = config_.srp.sun_position_i_m;
            sin.reflectivity_cr = config_.srp.reflectivity_cr;
            sin.area_m2 = config_.srp.area_m2;
            sin.mass_kg = out.mass_state.total_mass_kg;
            sin.occulting_bodies = config_.srp.occulting_bodies;
            const auto sres = physics::evaluate_solar_radiation_pressure(sin);
            if (!sres.ok) {
                out.fail_status = map_perturbation_status(sres.status);
                out.impact_body_id = sres.impact_body_id;
                out.error = sres.error;
                return false;
            }
            out.srp_in_shadow = sres.in_shadow;
            out.occulted_by_id = sres.occulted_by_id;
            srp_accel_i = sres.acceleration_i_m_s2;
        }

        if (config_.gravity_gradient.enabled) {
            physics::GravityGradientInput gin;
            gin.body_id = config_.gravity_gradient.body_id;
            gin.mu_m3_s2 = config_.gravity_gradient.mu_m3_s2;
            gin.min_radius_m = config_.gravity_gradient.min_radius_m;
            gin.r_sc_i_m = y.r_cm_i;
            gin.r_body_i_m = config_.gravity_gradient.body_position_i_m;
            gin.q_bi = q_u;
            gin.i_cm_b = out.mass_state.inertia_cm_kg_m2;
            const auto gres = physics::evaluate_gravity_gradient_torque(gin);
            if (!gres.ok) {
                out.fail_status = map_perturbation_status(gres.status);
                out.impact_body_id = gres.impact_body_id;
                out.error = gres.error;
                return false;
            }
            out.tau_gg_b = gres.torque_b_n_m;
        }

        // 8. analytical com velocity & inertia rate tensor in f_cm
        if (is_cv && !tank_outflow.empty()) {
            const bool any_flow = std::any_of(
                tank_outflow.begin(), tank_outflow.end(), [](double v) { return v != 0.0; });
            if (any_flow) {
                std::vector<double> signed_mdot(tank_outflow.size(), 0.0);
                for (std::size_t i = 0; i < tank_outflow.size(); ++i) {
                    signed_mdot[i] = -tank_outflow[i];
                }
                try {
                    out.com_dot_s = assembly_.evaluate_com_velocity_in_s(
                        y.tank_masses_kg, signed_mdot, out.mass_state);
                    out.i_dot_cm_b = compute_assembly_inertia_rate_cm_b(
                        assembly_, tank_transforms_, y.tank_masses_kg, signed_mdot, out.mass_state);
                } catch (const std::exception& ex) {
                    out.error = ex.what();
                    return false;
                }
            }
        }

        // 9. control-volume rotational dynamics (also handles constant inertia with i_dot=0, no nozzles)
        out.tau_thrust_b = main_tau_b;
        out.tau_rcs_b = rcs_tau_b;
        out.tau_ext_b = config_.external_torque_b_n_m + out.tau_drag_b + out.tau_gg_b +
                        ((config_.attitude_mode == AttitudeControlMode::PdExternalIdeal)
                             ? out.tau_pd_b
                             : math::Vec3{});

        physics::ControlVolumeRotationalInput cv_in;
        cv_in.i_cm_b = out.mass_state.inertia_cm_kg_m2;
        cv_in.i_dot_cm_b = out.i_dot_cm_b;
        cv_in.com_in_s_m = out.mass_state.com_in_s_m;
        cv_in.omega_b = y.omega_b;
        cv_in.wheel_momentum_b_n_m_s = out.h_w_b;
        cv_in.tau_thrust_b = out.tau_thrust_b + out.tau_rcs_b;
        cv_in.tau_rw_b = out.tau_rw_b;
        cv_in.tau_ext_b = out.tau_ext_b;
        cv_in.nozzles = std::move(nozzles);

        const auto cv_res = physics::evaluate_control_volume_omega_dot(cv_in);
        if (!cv_res.ok) {
            out.error = cv_res.error;
            return false;
        }
        out.has_active_outflow = cv_res.has_active_outflow;
        out.uses_point_exit_approx = cv_res.uses_point_exit_approx;

        // 10. translational acceleration
        out.net_force_b = main_force_b + rcs_force_b;
        out.net_force_i = q_u.rotate(out.net_force_b) + ext_force_i;
        out.net_accel_i = grav.acceleration_m_s2 + drag_accel_i + srp_accel_i +
                          (out.net_force_i / out.mass_state.total_mass_kg);

        if (!out.net_force_b.is_finite() || !out.net_force_i.is_finite() ||
            !out.net_accel_i.is_finite()) {
            out.error = "non-finite force or translational acceleration";
            return false;
        }

        out.dy = physics::ActuatedRigidBodyState::zero_like(y);
        out.dy.r_cm_i = y.v_cm_i;
        out.dy.v_cm_i = out.net_accel_i;
        out.dy.q_bi = q_u.derivative_from_body_omega(y.omega_b);
        out.dy.omega_b = cv_res.omega_dot_b;
        if (is_cv) {
            for (std::size_t i = 0; i < tank_outflow.size(); ++i) {
                out.dy.tank_masses_kg[i] = -tank_outflow[i];
            }
        }
        for (std::size_t w = 0; w < wheel_h_dot.size(); ++w) {
            out.dy.wheel_momenta_n_m_s[w] = wheel_h_dot[w];
        }

        if (!out.dy.is_finite()) {
            out.error = "non-finite actuated state derivative";
            return false;
        }

        out.ok = true;
        return true;
    }

    void apply_bundle_to_snapshot(const EvalBundle& b, SimStatus st, const std::string& err) {
        snap_.status = st;
        snap_.time_s = t_s_;
        snap_.last_accepted_time_s = t_s_;
        snap_.derived_telemetry_valid = true;
        snap_.rotational_mode = config_.rotational_mode;
        snap_.rotational_flow_model = "quasi_steady_no_internal_swirl";
        snap_.shadow_model = "cylindrical_umbra";
        snap_.nozzle_model = nozzle_model_;
        snap_.has_active_outflow = b.has_active_outflow;
        snap_.uses_point_exit_approx = b.uses_point_exit_approx;
        snap_.rwa_torque_saturated = b.rwa_torque_saturated;
        snap_.rwa_momentum_saturated = b.rwa_momentum_saturated;
        snap_.rwa_allocation_saturated = b.rwa_allocation_saturated;
        snap_.rcs_saturated = b.rcs_saturated;
        snap_.pd_saturated = b.pd_saturated;
        snap_.drag_active = b.drag_active;
        snap_.srp_in_shadow = b.srp_in_shadow;
        snap_.occulted_by_id = b.occulted_by_id;
        snap_.impact_body_id.clear();
        snap_.state = state_;
        snap_.total_mass_kg = b.mass_state.total_mass_kg;
        snap_.com_in_s_m = b.mass_state.com_in_s_m;
        snap_.com_dot_in_s_m_s = b.com_dot_s;
        snap_.inertia_cm_kg_m2 = b.mass_state.inertia_cm_kg_m2;
        snap_.i_dot_cm_b_kg_m2_s = b.i_dot_cm_b;
        snap_.wheel_momentum_b_n_m_s = b.h_w_b;
        snap_.tau_thrust_b_n_m = b.tau_thrust_b;
        snap_.tau_rw_b_n_m = b.tau_rw_b;
        snap_.tau_rcs_b_n_m = b.tau_rcs_b;
        snap_.tau_pd_b_n_m = b.tau_pd_b;
        snap_.tau_drag_b_n_m = b.tau_drag_b;
        snap_.tau_gg_b_n_m = b.tau_gg_b;
        snap_.tau_ext_b_n_m = b.tau_ext_b;
        snap_.rwa_residual_torque_b_n_m = b.rwa_residual_b;
        snap_.rcs_residual_torque_b_n_m = b.rcs_residual_b;
        snap_.net_force_b_n = b.net_force_b;
        snap_.net_force_i_n = b.net_force_i;
        snap_.net_accel_i_m_s2 = b.net_accel_i;
        snap_.omega_dot_b_rad_s2 = b.dy.omega_b;

        const math::Quat q_u = state_.q_bi.normalized();
        snap_.structural_datum = cad::reconstruct_structural_datum(
            state_.r_cm_i, state_.v_cm_i, q_u, state_.omega_b,
            b.mass_state.com_in_s_m, b.com_dot_s);
        snap_.linear_momentum_i_kg_m_s = state_.v_cm_i * b.mass_state.total_mass_kg;
        snap_.orbital_angular_momentum_i = state_.r_cm_i.cross(snap_.linear_momentum_i_kg_m_s);
        snap_.bus_spin_angular_momentum_i = physics::spin_angular_momentum_inertial(
            q_u, b.mass_state.inertia_cm_kg_m2, state_.omega_b);
        snap_.spin_angular_momentum_i =
            q_u.rotate(b.mass_state.inertia_cm_kg_m2 * state_.omega_b + b.h_w_b);
        snap_.rotational_kinetic_energy_j = physics::rotational_kinetic_energy_j(
            b.mass_state.inertia_cm_kg_m2, state_.omega_b);

        const double v2 = state_.v_cm_i.norm_sq();
        const double r = state_.r_cm_i.norm();
        const double pot = (config_.central_body.mu_m3_s2 > 0.0 && r > 0.0)
                               ? (-config_.central_body.mu_m3_s2 / r)
                               : 0.0;
        snap_.orbital_specific_energy_j_kg = 0.5 * v2 + pot;
        snap_.total_mechanical_energy_j =
            b.mass_state.total_mass_kg * snap_.orbital_specific_energy_j_kg +
            snap_.rotational_kinetic_energy_j;
        snap_.max_quat_norm_drift = max_quat_norm_drift_;
        snap_.tank_depleted = tank_depleted_;
        snap_.conservation = conservation_;
        snap_.accepted_steps = accepted_steps_;
        snap_.rejected_steps = rejected_steps_;
        snap_.error = err;
    }

    void clear_derived_telemetry() {
        snap_.derived_telemetry_valid = false;
        snap_.total_mass_kg = 0.0;
        snap_.structural_datum = cad::StructuralDatumState{};
        snap_.com_in_s_m = {};
        snap_.com_dot_in_s_m_s = {};
        snap_.inertia_cm_kg_m2 = math::Mat3::zero();
        snap_.i_dot_cm_b_kg_m2_s = math::Mat3::zero();
        snap_.wheel_momentum_b_n_m_s = {};
        snap_.tau_thrust_b_n_m = {};
        snap_.tau_rw_b_n_m = {};
        snap_.tau_rcs_b_n_m = {};
        snap_.tau_pd_b_n_m = {};
        snap_.tau_drag_b_n_m = {};
        snap_.tau_gg_b_n_m = {};
        snap_.tau_ext_b_n_m = {};
        snap_.rwa_residual_torque_b_n_m = {};
        snap_.rcs_residual_torque_b_n_m = {};
        snap_.net_force_b_n = {};
        snap_.net_force_i_n = {};
        snap_.net_accel_i_m_s2 = {};
        snap_.omega_dot_b_rad_s2 = {};
        snap_.linear_momentum_i_kg_m_s = {};
        snap_.orbital_angular_momentum_i = {};
        snap_.spin_angular_momentum_i = {};
        snap_.bus_spin_angular_momentum_i = {};
        snap_.rotational_kinetic_energy_j = 0.0;
        snap_.orbital_specific_energy_j_kg = 0.0;
        snap_.total_mechanical_energy_j = 0.0;
        snap_.has_active_outflow = false;
        snap_.uses_point_exit_approx = false;
        snap_.rwa_torque_saturated = false;
        snap_.rwa_momentum_saturated = false;
        snap_.rwa_allocation_saturated = false;
        snap_.rcs_saturated = false;
        snap_.pd_saturated = false;
        snap_.drag_active = false;
        snap_.srp_in_shadow = false;
        snap_.occulted_by_id.clear();
    }

    void fail_and_sync(SimStatus fail_status,
                       const std::string& impact_id,
                       const std::string& err) {
        status_ = fail_status;
        snap_.status = fail_status;
        snap_.time_s = t_s_;
        snap_.last_accepted_time_s = t_s_;
        snap_.state = state_;
        snap_.tank_depleted = tank_depleted_;
        snap_.accepted_steps = accepted_steps_;
        snap_.rejected_steps = rejected_steps_;
        snap_.max_quat_norm_drift = max_quat_norm_drift_;
        snap_.conservation = conservation_;
        snap_.impact_body_id = (fail_status == SimStatus::ImpactOrSingularity)
                                   ? impact_id
                                   : std::string{};
        snap_.error = err;

        std::vector<bool> active_tanks(tank_depleted_.size(), true);
        for (std::size_t i = 0; i < tank_depleted_.size(); ++i) {
            active_tanks[i] = !tank_depleted_[i];
        }
        EvalBundle derived;
        if (evaluate_rhs_bundle(t_s_, state_, throttles_at(t_s_), external_force_at(t_s_),
                                active_tanks, derived)) {
            apply_bundle_to_snapshot(derived, fail_status, err);
            snap_.impact_body_id = (fail_status == SimStatus::ImpactOrSingularity)
                                       ? impact_id
                                       : std::string{};
        } else {
            clear_derived_telemetry();
        }
    }

    // bounded dormand-prince 5(4) integrator over 13 + n_tanks + n_wheels state
    SimStatus integrate_smooth_segment(double t0_s,
                                       double t_end_s,
                                       const std::vector<double>& throttles,
                                       const math::Vec3& ext_force_i,
                                       const std::vector<bool>& active_tanks,
                                       bool& stopped_early_at_bound) {
        stopped_early_at_bound = false;
        const auto& cfg = config_.rk45;
        const bool is_cv = (config_.rotational_mode == ActuatedRotationalMode::ControlVolumeVariableMass);

        // dormand-prince 1980 butcher tableau
        constexpr double c2 = 1.0 / 5.0;
        constexpr double c3 = 3.0 / 10.0;
        constexpr double c4 = 4.0 / 5.0;
        constexpr double c5 = 8.0 / 9.0;

        constexpr double a21 = 1.0 / 5.0;
        constexpr double a31 = 3.0 / 40.0, a32 = 9.0 / 40.0;
        constexpr double a41 = 44.0 / 45.0, a42 = -56.0 / 15.0, a43 = 32.0 / 9.0;
        constexpr double a51 = 19372.0 / 6561.0, a52 = -25360.0 / 2187.0,
                         a53 = 64448.0 / 6561.0, a54 = -212.0 / 729.0;
        constexpr double a61 = 9017.0 / 3168.0, a62 = -355.0 / 33.0,
                         a63 = 46732.0 / 5247.0, a64 = 49.0 / 176.0, a65 = -5103.0 / 18656.0;

        constexpr double b1 = 35.0 / 384.0;
        constexpr double b3 = 500.0 / 1113.0;
        constexpr double b4 = 125.0 / 192.0;
        constexpr double b5 = -2187.0 / 6784.0;
        constexpr double b6 = 11.0 / 84.0;

        constexpr double e1 = 71.0 / 57600.0;
        constexpr double e3 = -71.0 / 16695.0;
        constexpr double e4 = 71.0 / 1920.0;
        constexpr double e5 = -17253.0 / 339200.0;
        constexpr double e6 = 22.0 / 525.0;
        constexpr double e7 = -1.0 / 40.0;

        double t = t0_s;
        physics::ActuatedRigidBodyState y = state_;
        y.q_bi = y.q_bi.normalized();
        double h = (rk45_h_hint_ > 0.0 && std::isfinite(rk45_h_hint_))
                       ? rk45_h_hint_
                       : cfg.h_initial_s;
        h = std::clamp(h, cfg.h_min_s, cfg.h_max_s);

        EvalBundle ev;
        if (!evaluate_rhs_bundle(t, y, throttles, ext_force_i, active_tanks, ev)) {
            fail_and_sync(ev.fail_status, ev.impact_body_id, ev.error);
            return status_;
        }

        physics::ActuatedRigidBodyState k1 = ev.dy;
        physics::ActuatedRigidBodyState k2 = physics::ActuatedRigidBodyState::zero_like(y);
        physics::ActuatedRigidBodyState k3 = physics::ActuatedRigidBodyState::zero_like(y);
        physics::ActuatedRigidBodyState k4 = physics::ActuatedRigidBodyState::zero_like(y);
        physics::ActuatedRigidBodyState k5 = physics::ActuatedRigidBodyState::zero_like(y);
        physics::ActuatedRigidBodyState k6 = physics::ActuatedRigidBodyState::zero_like(y);
        physics::ActuatedRigidBodyState k7 = physics::ActuatedRigidBodyState::zero_like(y);

        std::size_t consecutive_rejects = 0;
        bool prev_rejected = false;
        const std::size_t dim = y.dimension();
        const std::size_t nt = y.tank_count();

        auto stage_domain_ok = [&](const physics::ActuatedRigidBodyState& s) -> bool {
            if (!s.is_finite()) return false;
            if (is_cv && cfg.enforce_non_negative_tanks && !s.has_non_negative_tanks()) {
                return false;
            }
            if (cfg.enforce_wheel_bounds &&
                !physics::wheels_within_bounds(config_.reaction_wheels, s.wheel_momenta_n_m_s)) {
                return false;
            }
            return true;
        };

        auto commit_progress = [&]() {
            t_s_ = t;
            state_ = y;
            rk45_h_hint_ = h;
        };

        auto handle_stage_fail = [&](double step,
                                     SimStatus fail_st,
                                     const std::string& impact_id,
                                     const std::string& err) -> bool {
            h = 0.5 * step;
            prev_rejected = true;
            ++rejected_steps_;
            if (++consecutive_rejects > cfg.max_rejected_per_step || h < cfg.h_min_s) {
                commit_progress();
                fail_and_sync(fail_st, impact_id, err);
                return true;
            }
            return false;
        };

        // if nonlinear flow or torque puts a wheel or tank at boundary, snap and split cleanly
        auto maybe_snap_boundary = [&]() -> bool {
            bool snapped = false;
            if (is_cv) {
                for (std::size_t i = 0; i < nt; ++i) {
                    const double scale = std::max(1e-30, config_.initial_tank_masses_kg[i]);
                    if (active_tanks[i] && k1.tank_masses_kg[i] < 0.0 &&
                        y.tank_masses_kg[i] <= 1e-11 * scale) {
                        y.tank_masses_kg[i] = 0.0;
                        tank_depleted_[i] = true;
                        snapped = true;
                    }
                }
            }
            for (std::size_t w = 0; w < config_.reaction_wheels.size(); ++w) {
                const auto& ws = config_.reaction_wheels[w];
                const double scale =
                    std::max({1e-30, std::abs(ws.h_min_n_m_s), std::abs(ws.h_max_n_m_s)});
                const double tol = 1e-11 * scale;
                if (k1.wheel_momenta_n_m_s[w] > 0.0 &&
                    ws.h_max_n_m_s - y.wheel_momenta_n_m_s[w] <= tol) {
                    y.wheel_momenta_n_m_s[w] = ws.h_max_n_m_s;
                    snapped = true;
                } else if (k1.wheel_momenta_n_m_s[w] < 0.0 &&
                           y.wheel_momenta_n_m_s[w] - ws.h_min_n_m_s <= tol) {
                    y.wheel_momenta_n_m_s[w] = ws.h_min_n_m_s;
                    snapped = true;
                }
            }
            return snapped;
        };

        while (t < t_end_s) {
            if (accepted_steps_ >= cfg.max_total_steps) {
                commit_progress();
                fail_and_sync(SimStatus::MaxStepsExceeded, {},
                              "actuated rk45 exceeded max_total_steps");
                return status_;
            }

            if (t > t0_s && maybe_snap_boundary()) {
                stopped_early_at_bound = true;
                commit_progress();
                return SimStatus::Running;
            }

            const double remaining = t_end_s - t;
            const bool is_final = (h >= remaining);
            const double step = is_final ? remaining : h;

            auto eval_stage = [&](double ts,
                                  const physics::ActuatedRigidBodyState& s,
                                  physics::ActuatedRigidBodyState& k_out) -> bool {
                if (!stage_domain_ok(s)) {
                    ev.fail_status = SimStatus::NumericalError;
                    ev.impact_body_id.clear();
                    ev.error = "actuated rk45 trial stage left valid domain";
                    return false;
                }
                if (!evaluate_rhs_bundle(ts, s, throttles, ext_force_i, active_tanks, ev)) {
                    return false;
                }
                k_out = ev.dy;
                return k_out.is_finite();
            };

            const physics::ActuatedRigidBodyState s2 = y + step * (a21 * k1);
            if (!eval_stage(t + c2 * step, s2, k2)) {
                if (handle_stage_fail(step, ev.fail_status, ev.impact_body_id, ev.error)) {
                    return status_;
                }
                continue;
            }

            const physics::ActuatedRigidBodyState s3 = y + step * (a31 * k1 + a32 * k2);
            if (!eval_stage(t + c3 * step, s3, k3)) {
                if (handle_stage_fail(step, ev.fail_status, ev.impact_body_id, ev.error)) {
                    return status_;
                }
                continue;
            }

            const physics::ActuatedRigidBodyState s4 =
                y + step * (a41 * k1 + a42 * k2 + a43 * k3);
            if (!eval_stage(t + c4 * step, s4, k4)) {
                if (handle_stage_fail(step, ev.fail_status, ev.impact_body_id, ev.error)) {
                    return status_;
                }
                continue;
            }

            const physics::ActuatedRigidBodyState s5 =
                y + step * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4);
            if (!eval_stage(t + c5 * step, s5, k5)) {
                if (handle_stage_fail(step, ev.fail_status, ev.impact_body_id, ev.error)) {
                    return status_;
                }
                continue;
            }

            const physics::ActuatedRigidBodyState s6 =
                y + step * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5);
            if (!eval_stage(t + step, s6, k6)) {
                if (handle_stage_fail(step, ev.fail_status, ev.impact_body_id, ev.error)) {
                    return status_;
                }
                continue;
            }

            physics::ActuatedRigidBodyState y_next =
                y + step * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6);
            if (!eval_stage(t + step, y_next, k7)) {
                if (handle_stage_fail(step, ev.fail_status, ev.impact_body_id, ev.error)) {
                    return status_;
                }
                continue;
            }

            const physics::ActuatedRigidBodyState err =
                step * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * k7);
            double err_sq_sum = 0.0;
            for (std::size_t j = 0; j < dim; ++j) {
                const double scale =
                    cfg.atol_for(j, nt) +
                    cfg.rtol * std::max(std::abs(y.at(j)), std::abs(y_next.at(j)));
                const double ratio = err.at(j) / scale;
                err_sq_sum += ratio * ratio;
            }
            const double err_norm = std::sqrt(err_sq_sum / static_cast<double>(dim));
            if (!std::isfinite(err_norm)) {
                commit_progress();
                fail_and_sync(SimStatus::NumericalError, {}, "non-finite rk45 error norm");
                return status_;
            }

            if (err_norm <= 1.0) {
                const double q_norm = y_next.q_bi.norm();
                if (!std::isfinite(q_norm) || q_norm < cfg.quat_min_norm) {
                    commit_progress();
                    fail_and_sync(SimStatus::NumericalError, {}, "degenerate quaternion after step");
                    return status_;
                }
                const double drift = std::abs(q_norm - 1.0);
                if (drift > max_quat_norm_drift_) {
                    max_quat_norm_drift_ = drift;
                }
                y_next.q_bi = {y_next.q_bi.w / q_norm, y_next.q_bi.x / q_norm,
                               y_next.q_bi.y / q_norm, y_next.q_bi.z / q_norm};

                t = is_final ? t_end_s : (t + step);
                y = std::move(y_next);
                ++accepted_steps_;
                consecutive_rejects = 0;

                if (!is_final) {
                    // recompute k1 at normalized accepted state to keep fsal consistent
                    if (!evaluate_rhs_bundle(t, y, throttles, ext_force_i, active_tanks, ev)) {
                        commit_progress();
                        fail_and_sync(ev.fail_status, ev.impact_body_id, ev.error);
                        return status_;
                    }
                    k1 = ev.dy;
                    const double fac_raw =
                        (err_norm == 0.0) ? 5.0 : (0.9 * std::pow(err_norm, -0.2));
                    const double max_fac = prev_rejected ? 1.0 : 5.0;
                    const double fac = std::clamp(fac_raw, 0.2, max_fac);
                    h = std::clamp(step * fac, cfg.h_min_s, cfg.h_max_s);
                }
                prev_rejected = false;
            } else {
                const double fac = std::clamp(0.9 * std::pow(err_norm, -0.2), 0.1, 0.8);
                const double new_h = step * fac;
                prev_rejected = true;
                ++rejected_steps_;
                if (++consecutive_rejects > cfg.max_rejected_per_step || new_h < cfg.h_min_s) {
                    commit_progress();
                    fail_and_sync(SimStatus::StepSizeUnderflow, {},
                                  "actuated rk45 step size underflow");
                    return status_;
                }
                h = new_h;
            }
        }

        commit_progress();
        return SimStatus::Running;
    }
};

} // namespace warpcad::simulation
