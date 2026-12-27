#pragma once

#include "physics/dynamics/translational_state.hpp"

#include <cstddef>
#include <string>

namespace warpcad::simulation {

enum class SimStatus {
    Ready,
    Running,
    Completed,
    ImpactOrSingularity,
    StepSizeUnderflow,
    MaxStepsExceeded,
    NumericalError,
    InvalidConfig,
};

// immutable snapshot exposed to cli/gui/visualization consumers
struct SimulationSnapshot {
    SimStatus status = SimStatus::Ready;
    bool engine_flameout = false;
    std::size_t accepted_steps = 0;
    std::size_t rejected_steps = 0;
    physics::TranslationalTelemetry telemetry{};
    std::string error{};
};

} // namespace warpcad::simulation
