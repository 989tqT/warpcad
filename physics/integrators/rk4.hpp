#pragma once

#include "physics/dynamics/translational_state.hpp"

#include <cmath>
#include <cstddef>

namespace warpcad::physics {

enum class IntegratorStatus {
    Ok,
    RhsError,
    StepSizeUnderflow,
    MaxStepsExceeded,
    InvalidConfig,
};

struct StepResult {
    IntegratorStatus status = IntegratorStatus::Ok;
    State7 state{};
    double next_t_s = 0.0;
};

// classical fixed-step 4th-order runge-kutta step
// rhs(t, y, dy_out) returns false on singularity/impact or numerical error
template <typename RhsFn>
StepResult rk4_step(double t_s, double dt_s, const State7& y, RhsFn&& rhs) {
    if (!std::isfinite(t_s) || !std::isfinite(dt_s) || dt_s <= 0.0 || !y.is_finite()) {
        return {IntegratorStatus::InvalidConfig, y, t_s};
    }

    State7 k1{}, k2{}, k3{}, k4{};
    if (!rhs(t_s, y, k1) || !k1.is_finite()) {
        return {IntegratorStatus::RhsError, y, t_s};
    }

    const State7 y2 = y + (0.5 * dt_s) * k1;
    if (!y2.is_finite() || !rhs(t_s + 0.5 * dt_s, y2, k2) || !k2.is_finite()) {
        return {IntegratorStatus::RhsError, y, t_s};
    }

    const State7 y3 = y + (0.5 * dt_s) * k2;
    if (!y3.is_finite() || !rhs(t_s + 0.5 * dt_s, y3, k3) || !k3.is_finite()) {
        return {IntegratorStatus::RhsError, y, t_s};
    }

    const State7 y4 = y + dt_s * k3;
    if (!y4.is_finite() || !rhs(t_s + dt_s, y4, k4) || !k4.is_finite()) {
        return {IntegratorStatus::RhsError, y, t_s};
    }

    const State7 y_next = y + (dt_s / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    if (!y_next.is_finite()) {
        return {IntegratorStatus::RhsError, y, t_s};
    }
    return {IntegratorStatus::Ok, y_next, t_s + dt_s};
}

} // namespace warpcad::physics
