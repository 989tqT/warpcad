#pragma once

#include "physics/thermal/thermal_network.hpp"
#include "simulation/simulation_state.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace warpcad::simulation {

struct ThermalRk45Config {
    double rtol = 1e-10;
    double atol_temperature_k = 1e-9; // dedicated kelvin tolerance
    double atol_energy_j = 1e-6;      // dedicated joule tolerance
    double h_initial_s = 1.0;
    double h_min_s = 1e-12;
    double h_max_s = 60.0;
    std::size_t max_rejected_per_step = 32;
    std::size_t max_total_steps = 200000;
    std::size_t max_segments = 10000;

    bool is_valid() const {
        return std::isfinite(rtol) && rtol > 0.0 &&
               std::isfinite(atol_temperature_k) && atol_temperature_k > 0.0 &&
               std::isfinite(atol_energy_j) && atol_energy_j > 0.0 &&
               std::isfinite(h_initial_s) && h_initial_s > 0.0 &&
               std::isfinite(h_min_s) && h_min_s > 0.0 &&
               std::isfinite(h_max_s) && h_max_s >= h_min_s &&
               max_rejected_per_step > 0 && max_total_steps > 0 && max_segments > 0;
    }
};

struct ThermalNetworkConfig {
    std::vector<physics::ThermalNodeSpec> nodes{};
    std::vector<physics::ThermalConductiveLinkSpec> conductive_links{};
    std::vector<physics::ThermalRadiativeLinkSpec> radiative_links{};
    std::vector<physics::ThermalSurfaceSpec> surfaces{};
    std::vector<physics::EnvironmentPortSample> environment_samples{};
    std::vector<physics::HeatLoadPortSample> heat_loads{};
    ThermalRk45Config rk45{};
};

// immutable thermal snapshot exposing augmented boundary energy residual
struct ThermalSnapshot {
    SimStatus status = SimStatus::Ready;
    double time_s = 0.0;
    double last_accepted_time_s = 0.0;
    bool derived_telemetry_valid = false;
    std::vector<std::string> node_ids{};
    std::vector<double> temperatures_k{};
    double e_boundary_j = 0.0;
    double initial_thermal_energy_j = 0.0;
    double total_thermal_energy_j = 0.0;
    double energy_balance_residual_j = 0.0;
    double total_q_in_w = 0.0;
    double total_q_space_w = 0.0;
    std::vector<double> node_q_sol_w{};
    std::vector<double> node_q_int_w{};
    std::vector<double> node_q_space_w{};
    physics::ConservationTag total_thermal_energy_tag = physics::ConservationTag::DiagnosticOnly;
    physics::ConservationTag energy_balance_residual_tag = physics::ConservationTag::ConservedCheck;
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
    std::string error{};
};

// standalone lumped-node thermal runner with bounded dormand-prince rk45
// zero dependency on eps or phase 4 simulation runners
class ThermalRunner {
public:
    explicit ThermalRunner(ThermalNetworkConfig config) : config_(std::move(config)) {
        reset();
    }

    void reset() {
        net_ = physics::CompiledThermalNetwork{};
        env_samples_.clear();
        heat_loads_.clear();
        temperatures_k_.clear();
        e_boundary_j_ = 0.0;
        initial_energy_j_ = 0.0;
        t_s_ = 0.0;
        rk45_h_hint_ = 1.0;
        accepted_steps_ = 0;
        rejected_steps_ = 0;
        status_ = SimStatus::Ready;
        snap_ = ThermalSnapshot{};

        if (!config_.rk45.is_valid()) {
            set_invalid("invalid ThermalRk45Config");
            return;
        }
        std::string err;
        const auto nst = physics::compile_thermal_network(
            config_.nodes, config_.conductive_links, config_.radiative_links,
            config_.surfaces, net_, err);
        if (nst != physics::ThermalStatus::Ok) {
            fail_init(map_status(nst), err);
            return;
        }
        const auto est = physics::validate_environment_samples(
            config_.environment_samples, env_samples_, err);
        if (est != physics::ThermalStatus::Ok) {
            fail_init(map_status(est), err);
            return;
        }
        const auto hst = physics::validate_heat_load_samples(
            net_, config_.heat_loads, heat_loads_, err);
        if (hst != physics::ThermalStatus::Ok) {
            fail_init(map_status(hst), err);
            return;
        }

        const std::size_t n = net_.node_count();
        temperatures_k_.resize(n, 0.0);
        snap_.node_ids.reserve(n);
        double e0 = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            temperatures_k_[i] = net_.nodes[i].initial_temperature_k;
            snap_.node_ids.push_back(net_.nodes[i].id);
            e0 += net_.nodes[i].heat_capacity_j_k * temperatures_k_[i];
            if (!std::isfinite(e0)) {
                fail_init(SimStatus::NumericalError, "initial total thermal energy overflow");
                return;
            }
        }
        initial_energy_j_ = e0;
        rk45_h_hint_ = std::clamp(config_.rk45.h_initial_s, config_.rk45.h_min_s, config_.rk45.h_max_s);
        closed_adiabatic_ = physics::is_closed_adiabatic_network(net_, heat_loads_);

        const bool require_env = !net_.surfaces.empty();
        const auto* env0 = find_env_sample(0.0);
        if (require_env && env0 == nullptr) {
            // allow deferred coverage only if run_until supplies start outside 0; init snapshot still safe
            snap_.status = SimStatus::Ready;
            snap_.time_s = 0.0;
            snap_.last_accepted_time_s = 0.0;
            snap_.temperatures_k = temperatures_k_;
            snap_.e_boundary_j = 0.0;
            snap_.initial_thermal_energy_j = initial_energy_j_;
            snap_.total_thermal_energy_j = initial_energy_j_;
            snap_.energy_balance_residual_j = 0.0;
            snap_.total_thermal_energy_tag = closed_adiabatic_
                                                 ? physics::ConservationTag::ConservedCheck
                                                 : physics::ConservationTag::DiagnosticOnly;
            snap_.energy_balance_residual_tag = physics::ConservationTag::ConservedCheck;
            return;
        }

        const auto active0 = active_loads_at(0.0);
        const auto rhs0 = physics::evaluate_thermal_rhs(net_, temperatures_k_, env0, active0);
        if (!rhs0.ok) {
            fail_init(map_status(rhs0.status), rhs0.error);
            return;
        }
        if (!apply_snapshot(rhs0, SimStatus::Ready, {})) {
            fail_init(SimStatus::NumericalError, "non-finite thermal snapshot energy or residual");
            return;
        }
    }

    SimStatus status() const { return status_; }
    const ThermalSnapshot& snapshot() const { return snap_; }

    SimStatus run_until(double target_t_s) {
        if (is_terminal_failure(status_)) {
            return status_;
        }
        if (!std::isfinite(target_t_s) || target_t_s < t_s_) {
            fail_and_sync(SimStatus::InvalidConfig, "target_t_s must be finite and >= current time");
            return status_;
        }
        if (target_t_s == t_s_) {
            status_ = SimStatus::Completed;
            snap_.status = status_;
            return status_;
        }

        // fail closed if environment samples are required or provided but do not cover [t_s_, target_t_s)
        if (!net_.surfaces.empty() || !env_samples_.empty()) {
            std::string cov_err;
            if (!check_env_coverage(t_s_, target_t_s, cov_err)) {
                fail_and_sync(SimStatus::InvalidConfig, cov_err);
                return status_;
            }
        }

        status_ = SimStatus::Running;
        std::size_t segments = 0;

        while (t_s_ < target_t_s) {
            if (++segments > config_.rk45.max_segments) {
                fail_and_sync(SimStatus::MaxStepsExceeded, "exceeded maximum thermal event segments");
                return status_;
            }

            const double t_seg_end = next_event_time(t_s_, target_t_s);
            const auto* env_s = find_env_sample(t_s_);
            if (!net_.surfaces.empty() && env_s == nullptr) {
                fail_and_sync(SimStatus::InvalidConfig, "missing EnvironmentPortSample at segment start");
                return status_;
            }
            const auto active = active_loads_at(t_s_);
            const SimStatus seg_st = integrate_smooth_segment(t_s_, t_seg_end, env_s, active);
            if (seg_st != SimStatus::Running) {
                return status_;
            }
            t_s_ = t_seg_end;
        }

        const auto* env_f = find_env_sample(t_s_);
        const auto active_f = active_loads_at(t_s_);
        if (net_.surfaces.empty() || env_f != nullptr) {
            const auto rhs_f = physics::evaluate_thermal_rhs(net_, temperatures_k_, env_f, active_f);
            if (!rhs_f.ok) {
                fail_and_sync(map_status(rhs_f.status), rhs_f.error);
                return status_;
            }
            if (!apply_snapshot(rhs_f, SimStatus::Completed, {})) {
                fail_and_sync(SimStatus::NumericalError,
                              "non-finite thermal snapshot energy or residual");
                return status_;
            }
        } else {
            // exact end of final half-open environment interval: reuse last interval for instantaneous display
            const auto* env_prev = find_env_sample_inclusive_end(t_s_);
            if (env_prev == nullptr) {
                fail_and_sync(SimStatus::NumericalError,
                              "missing environment sample for final thermal telemetry");
                return status_;
            }
            const auto rhs_f =
                physics::evaluate_thermal_rhs(net_, temperatures_k_, env_prev, active_f);
            if (!rhs_f.ok) {
                fail_and_sync(map_status(rhs_f.status), rhs_f.error);
                return status_;
            }
            if (!apply_snapshot(rhs_f, SimStatus::Completed, {})) {
                fail_and_sync(SimStatus::NumericalError,
                              "non-finite thermal snapshot energy or residual");
                return status_;
            }
        }
        status_ = SimStatus::Completed;
        return status_;
    }

    SimStatus step(double dt_s) {
        if (is_terminal_failure(status_)) {
            return status_;
        }
        if (!std::isfinite(dt_s) || dt_s <= 0.0) {
            fail_and_sync(SimStatus::InvalidConfig, "step dt_s must be finite and positive");
            return status_;
        }
        return run_until(t_s_ + dt_s);
    }

private:
    ThermalNetworkConfig config_;
    physics::CompiledThermalNetwork net_{};
    std::vector<physics::CompiledEnvironmentSample> env_samples_{};
    std::vector<physics::CompiledHeatLoadSample> heat_loads_{};
    std::vector<double> temperatures_k_{};
    double e_boundary_j_ = 0.0;
    double initial_energy_j_ = 0.0;
    double t_s_ = 0.0;
    double rk45_h_hint_ = 1.0;
    bool closed_adiabatic_ = false;
    std::size_t accepted_steps_ = 0;
    std::size_t rejected_steps_ = 0;
    SimStatus status_ = SimStatus::Ready;
    ThermalSnapshot snap_{};

    static bool is_terminal_failure(SimStatus s) {
        return s == SimStatus::ImpactOrSingularity ||
               s == SimStatus::StepSizeUnderflow ||
               s == SimStatus::MaxStepsExceeded ||
               s == SimStatus::NumericalError ||
               s == SimStatus::InvalidConfig;
    }

    static SimStatus map_status(physics::ThermalStatus st) {
        if (st == physics::ThermalStatus::InvalidInput) {
            return SimStatus::InvalidConfig;
        }
        return SimStatus::NumericalError;
    }

    void set_invalid(const std::string& err) {
        fail_init(SimStatus::InvalidConfig, err);
    }

    void fail_init(SimStatus st, const std::string& err) {
        status_ = st;
        snap_ = ThermalSnapshot{};
        snap_.status = st;
        snap_.error = err;
    }

    const physics::CompiledEnvironmentSample* find_env_sample(double t) const {
        for (const auto& s : env_samples_) {
            if (t >= s.start_s && t < s.end_s) {
                return &s;
            }
        }
        return nullptr;
    }

    const physics::CompiledEnvironmentSample* find_env_sample_inclusive_end(double t) const {
        for (const auto& s : env_samples_) {
            if (t > s.start_s && t <= s.end_s) {
                return &s;
            }
        }
        return nullptr;
    }

    bool check_env_coverage(double t0, double t1, std::string& err_out) const {
        if (env_samples_.empty()) {
            err_out = "missing EnvironmentPortSample coverage over requested interval";
            return false;
        }
        double cursor = t0;
        for (const auto& s : env_samples_) {
            if (s.end_s <= cursor) {
                continue;
            }
            if (s.start_s > cursor) {
                err_out = "gap in EnvironmentPortSample coverage";
                return false;
            }
            cursor = s.end_s;
            if (cursor >= t1) {
                return true;
            }
        }
        err_out = "EnvironmentPortSample schedule ends before target_t_s";
        return false;
    }

    std::vector<physics::CompiledHeatLoadSample> active_loads_at(double t) const {
        std::vector<physics::CompiledHeatLoadSample> active;
        for (const auto& h : heat_loads_) {
            if (t >= h.start_s && t < h.end_s) {
                active.push_back(h);
            }
        }
        return active;
    }

    double next_event_time(double t_now, double t_target) const {
        double next = t_target;
        auto consider = [&](double edge) {
            if (edge > t_now && edge < next) {
                next = edge;
            }
        };
        for (const auto& s : env_samples_) {
            consider(s.start_s);
            consider(s.end_s);
        }
        for (const auto& h : heat_loads_) {
            consider(h.start_s);
            consider(h.end_s);
        }
        return next;
    }

    SimStatus integrate_smooth_segment(
        double t0,
        double t1,
        const physics::CompiledEnvironmentSample* env_s,
        const std::vector<physics::CompiledHeatLoadSample>& active) {
        // dormand-prince 5(4) tableau coefficients
        constexpr double a21 = 1.0 / 5.0;
        constexpr double a31 = 3.0 / 40.0, a32 = 9.0 / 40.0;
        constexpr double a41 = 44.0 / 45.0, a42 = -56.0 / 15.0, a43 = 32.0 / 9.0;
        constexpr double a51 = 19372.0 / 6561.0, a52 = -25360.0 / 2187.0,
                         a53 = 64448.0 / 6561.0, a54 = -212.0 / 729.0;
        constexpr double a61 = 9017.0 / 3168.0, a62 = -355.0 / 33.0,
                         a63 = 46732.0 / 5247.0, a64 = 49.0 / 176.0, a65 = -5103.0 / 18656.0;
        constexpr double b1 = 35.0 / 384.0, b3 = 500.0 / 1113.0, b4 = 125.0 / 192.0,
                         b5 = -2187.0 / 6784.0, b6 = 11.0 / 84.0;
        constexpr double e1 = 71.0 / 57600.0, e3 = -71.0 / 16695.0, e4 = 71.0 / 1920.0,
                         e5 = -17253.0 / 339200.0, e6 = 22.0 / 525.0, e7 = -1.0 / 40.0;

        const std::size_t n = net_.node_count();
        const std::size_t dim = n + 1; // [T_0..T_{n-1}, E_boundary]
        const auto& cfg = config_.rk45;

        double t = t0;
        double h = std::clamp(rk45_h_hint_, cfg.h_min_s, cfg.h_max_s);

        auto eval_stage = [&](const std::vector<double>& y,
                              std::vector<double>& dy_out,
                              physics::ThermalRhsResult& res_out) -> int {
            std::vector<double> temps(y.begin(), y.begin() + static_cast<std::ptrdiff_t>(n));
            res_out = physics::evaluate_thermal_rhs(net_, temps, env_s, active);
            if (!res_out.ok) {
                if (res_out.non_positive_temperature) {
                    return 1; // reject oversized trial step and shrink h
                }
                return -1; // hard numerical or config error
            }
            dy_out.assign(dim, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                dy_out[i] = res_out.dT_dt_k_s[i];
            }
            dy_out[n] = res_out.dE_boundary_dt_w;
            return 0;
        };

        auto pack_state = [&]() {
            std::vector<double> y(dim, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                y[i] = temperatures_k_[i];
            }
            y[n] = e_boundary_j_;
            return y;
        };

        std::vector<double> y = pack_state();
        std::vector<double> k1, k2, k3, k4, k5, k6, k7;
        physics::ThermalRhsResult r_tmp;
        if (eval_stage(y, k1, r_tmp) != 0) {
            fail_and_sync(map_status(r_tmp.status), r_tmp.error);
            return status_;
        }

        std::vector<double> y_tmp(dim, 0.0);
        std::vector<double> y_next(dim, 0.0);

        while (t < t1) {
            if (accepted_steps_ >= cfg.max_total_steps) {
                fail_and_sync(SimStatus::MaxStepsExceeded, "exceeded maximum thermal rk45 steps");
                return status_;
            }

            const double rem = t1 - t;
            bool clamped_to_end = false;
            if (h >= rem) {
                h = rem;
                clamped_to_end = true;
            } else if (h < cfg.h_min_s) {
                fail_and_sync(SimStatus::StepSizeUnderflow, "thermal rk45 step size underflow");
                return status_;
            }

            bool step_accepted = false;
            std::size_t rej_this = 0;
            while (!step_accepted) {
                auto reject_and_shrink = [&](double factor) -> bool {
                    ++rejected_steps_;
                    ++rej_this;
                    if (rej_this > cfg.max_rejected_per_step) {
                        fail_and_sync(SimStatus::MaxStepsExceeded,
                                      "exceeded max rejected thermal rk45 attempts per step");
                        return false;
                    }
                    const double next_h = h * factor;
                    if (!std::isfinite(next_h) || (!clamped_to_end && next_h < cfg.h_min_s) ||
                        (clamped_to_end && next_h < std::min(cfg.h_min_s, rem * 1e-15))) {
                        fail_and_sync(SimStatus::StepSizeUnderflow,
                                      "thermal rk45 step size underflow");
                        return false;
                    }
                    h = next_h;
                    clamped_to_end = false;
                    return true;
                };

                // stage 2
                for (std::size_t i = 0; i < dim; ++i) y_tmp[i] = y[i] + h * (a21 * k1[i]);
                int rc = eval_stage(y_tmp, k2, r_tmp);
                if (rc < 0) { fail_and_sync(map_status(r_tmp.status), r_tmp.error); return status_; }
                if (rc > 0) { if (!reject_and_shrink(0.5)) return status_; continue; }

                // stage 3
                for (std::size_t i = 0; i < dim; ++i) y_tmp[i] = y[i] + h * (a31 * k1[i] + a32 * k2[i]);
                rc = eval_stage(y_tmp, k3, r_tmp);
                if (rc < 0) { fail_and_sync(map_status(r_tmp.status), r_tmp.error); return status_; }
                if (rc > 0) { if (!reject_and_shrink(0.5)) return status_; continue; }

                // stage 4
                for (std::size_t i = 0; i < dim; ++i) y_tmp[i] = y[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
                rc = eval_stage(y_tmp, k4, r_tmp);
                if (rc < 0) { fail_and_sync(map_status(r_tmp.status), r_tmp.error); return status_; }
                if (rc > 0) { if (!reject_and_shrink(0.5)) return status_; continue; }

                // stage 5
                for (std::size_t i = 0; i < dim; ++i)
                    y_tmp[i] = y[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
                rc = eval_stage(y_tmp, k5, r_tmp);
                if (rc < 0) { fail_and_sync(map_status(r_tmp.status), r_tmp.error); return status_; }
                if (rc > 0) { if (!reject_and_shrink(0.5)) return status_; continue; }

                // stage 6
                for (std::size_t i = 0; i < dim; ++i)
                    y_tmp[i] = y[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] +
                                           a64 * k4[i] + a65 * k5[i]);
                rc = eval_stage(y_tmp, k6, r_tmp);
                if (rc < 0) { fail_and_sync(map_status(r_tmp.status), r_tmp.error); return status_; }
                if (rc > 0) { if (!reject_and_shrink(0.5)) return status_; continue; }

                // 5th-order candidate and fsal stage 7
                for (std::size_t i = 0; i < dim; ++i)
                    y_next[i] = y[i] + h * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] + b6 * k6[i]);
                rc = eval_stage(y_next, k7, r_tmp);
                if (rc < 0) { fail_and_sync(map_status(r_tmp.status), r_tmp.error); return status_; }
                if (rc > 0) { if (!reject_and_shrink(0.5)) return status_; continue; }

                // separate component tolerances: kelvin for temperatures, joule for e_boundary
                double err_rms_sq = 0.0;
                for (std::size_t i = 0; i < dim; ++i) {
                    const double err_i = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] +
                                              e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
                    const double atol_i = (i < n) ? cfg.atol_temperature_k : cfg.atol_energy_j;
                    const double scale_i = atol_i + cfg.rtol * std::max(std::abs(y[i]), std::abs(y_next[i]));
                    const double ratio = err_i / scale_i;
                    if (!std::isfinite(ratio)) {
                        fail_and_sync(SimStatus::NumericalError, "non-finite thermal rk45 error ratio");
                        return status_;
                    }
                    err_rms_sq += ratio * ratio;
                }
                const double err_norm = std::sqrt(err_rms_sq / static_cast<double>(dim));

                if (err_norm <= 1.0) {
                    t = clamped_to_end ? t1 : (t + h);
                    t_s_ = t;
                    y = y_next;
                    for (std::size_t i = 0; i < n; ++i) {
                        temperatures_k_[i] = y[i];
                    }
                    e_boundary_j_ = y[n];
                    k1 = k7;
                    ++accepted_steps_;
                    step_accepted = true;
                    const double grow =
                        (err_norm == 0.0) ? 4.0 : std::clamp(0.9 * std::pow(err_norm, -0.2), 0.2, 4.0);
                    rk45_h_hint_ = std::clamp(h * grow, cfg.h_min_s, cfg.h_max_s);
                    if (!clamped_to_end) {
                        h = rk45_h_hint_;
                    }
                } else {
                    const double shrink = std::clamp(0.9 * std::pow(err_norm, -0.2), 0.1, 0.5);
                    if (!reject_and_shrink(shrink)) {
                        return status_;
                    }
                }
            }
        }

        return SimStatus::Running;
    }

    bool apply_snapshot(const physics::ThermalRhsResult& rhs,
                        SimStatus st,
                        const std::string& err) {
        const std::size_t n = net_.node_count();
        double total_e = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            total_e += net_.nodes[i].heat_capacity_j_k * temperatures_k_[i];
        }
        const double residual = (total_e - initial_energy_j_) - e_boundary_j_;
        const bool valid = std::isfinite(total_e) && std::isfinite(initial_energy_j_) &&
                           std::isfinite(e_boundary_j_) && std::isfinite(residual) &&
                           std::isfinite(rhs.total_q_in_w) && std::isfinite(rhs.total_q_space_w);
        if (!valid) {
            return false;
        }
        snap_.status = st;
        snap_.time_s = t_s_;
        snap_.last_accepted_time_s = t_s_;
        snap_.derived_telemetry_valid = true;
        snap_.temperatures_k = temperatures_k_;
        snap_.e_boundary_j = e_boundary_j_;
        snap_.initial_thermal_energy_j = initial_energy_j_;
        snap_.total_thermal_energy_j = total_e;
        snap_.energy_balance_residual_j = residual;
        snap_.total_q_in_w = rhs.total_q_in_w;
        snap_.total_q_space_w = rhs.total_q_space_w;
        snap_.node_q_sol_w = rhs.node_q_sol_w;
        snap_.node_q_int_w = rhs.node_q_int_w;
        snap_.node_q_space_w = rhs.node_q_space_w;
        snap_.total_thermal_energy_tag = closed_adiabatic_
                                             ? physics::ConservationTag::ConservedCheck
                                             : physics::ConservationTag::DiagnosticOnly;
        snap_.energy_balance_residual_tag = physics::ConservationTag::ConservedCheck;
        snap_.accepted_steps = accepted_steps_;
        snap_.rejected_steps = rejected_steps_;
        snap_.error = err;
        return true;
    }

    void fail_and_sync(SimStatus fail_status, const std::string& err) {
        status_ = fail_status;
        snap_.status = fail_status;
        snap_.time_s = t_s_;
        snap_.last_accepted_time_s = t_s_;
        snap_.temperatures_k = temperatures_k_;
        snap_.e_boundary_j = e_boundary_j_;
        snap_.accepted_steps = accepted_steps_;
        snap_.rejected_steps = rejected_steps_;
        snap_.error = err;

        const auto* env_s = find_env_sample(t_s_);
        if (env_s == nullptr) {
            env_s = find_env_sample_inclusive_end(t_s_);
        }
        const auto active = active_loads_at(t_s_);
        const auto rhs = physics::evaluate_thermal_rhs(net_, temperatures_k_, env_s, active);
        if (!rhs.ok || !apply_snapshot(rhs, fail_status, err)) {
            snap_.derived_telemetry_valid = false;
            snap_.total_thermal_energy_j = 0.0;
            snap_.energy_balance_residual_j = 0.0;
            snap_.total_q_in_w = 0.0;
            snap_.total_q_space_w = 0.0;
            snap_.node_q_sol_w.clear();
            snap_.node_q_int_w.clear();
            snap_.node_q_space_w.clear();
        }
    }
};

} // namespace warpcad::simulation
