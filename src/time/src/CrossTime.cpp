#include <cfd/time/Time.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cfd {
double Time::crossStepSize(const CrossState& state, const Physics& physics, double cfl,
    double remaining, double linearViscosity, double quadraticViscosity) const {
    if (method_ != "cross") throw std::invalid_argument("cross integrator is not selected");
    if (!std::isfinite(cfl) || cfl <= 0.0 || !std::isfinite(remaining) || remaining <= 0.0)
        throw std::invalid_argument("invalid CFL or remaining time");
    double result = remaining;
    for (std::size_t index = 0; index < state.mass.size(); ++index) {
        const double width = state.positions[index + 1] - state.positions[index];
        const double density = state.mass[index] / width;
        const double energy = state.specificEnergy[index];
        const double sound = std::sqrt(physics.gamma() * (physics.gamma() - 1.0) * energy);
        const double compression = std::max(0.0, state.velocities[index] - state.velocities[index + 1]);
        const double speed = sound * (1.0 + linearViscosity)
            + 2.0 * quadraticViscosity * compression;
        if (!std::isfinite(width) || !std::isfinite(density) || !std::isfinite(speed)
            || width <= 0.0 || density <= 0.0 || energy <= 0.0 || speed <= 0.0)
            throw std::domain_error("invalid Lagrangian CFL at index " + std::to_string(index));
        result = std::min(result, cfl * width / speed);
    }
    if (!std::isfinite(result) || result <= 0.0)
        throw std::domain_error("invalid Lagrangian time step");
    return result;
}

CrossState Time::crossPredict(const CrossState& state, const CrossSpatial& spatial,
    double dt, double gamma, bool fixedEnds) const {
    if (method_ != "cross") throw std::invalid_argument("cross integrator is not selected");
    CrossState result = state;
    const std::size_t cells = state.mass.size();
    for (std::size_t index = 0; index <= cells; ++index) {
        result.velocities[index] += 0.5 * dt * spatial.acceleration[index];
        if (fixedEnds && (index == 0 || index == cells)) result.velocities[index] = 0.0;
        result.positions[index] += dt * result.velocities[index];
    }
    for (std::size_t index = 0; index < cells; ++index) {
        const double oldWidth = state.positions[index + 1] - state.positions[index];
        const double newWidth = result.positions[index + 1] - result.positions[index];
        const double volumeChange = newWidth - oldWidth;
        const double coefficient = 0.5 * (gamma - 1.0) * volumeChange;
        const double numerator = state.specificEnergy[index] * (1.0 - coefficient / oldWidth)
            - spatial.viscosity[index] * volumeChange / state.mass[index];
        const double denominator = 1.0 + coefficient / newWidth;
        if (!std::isfinite(newWidth) || newWidth <= 0.0 || denominator <= 0.0)
            throw std::domain_error("cross mesh tangling at cell " + std::to_string(index));
        result.specificEnergy[index] = numerator / denominator;
        if (!std::isfinite(result.specificEnergy[index]) || result.specificEnergy[index] <= 0.0)
            throw std::domain_error("cross internal energy failed at cell " + std::to_string(index));
    }
    result.time += dt;
    return result;
}

void Time::crossCorrect(CrossState& state, const CrossSpatial& spatial,
    double dt, bool fixedEnds) const {
    if (method_ != "cross") throw std::invalid_argument("cross integrator is not selected");
    const std::size_t cells = state.mass.size();
    for (std::size_t index = 0; index <= cells; ++index) {
        state.velocities[index] += 0.5 * dt * spatial.acceleration[index];
        if (fixedEnds && (index == 0 || index == cells)) state.velocities[index] = 0.0;
        if (!std::isfinite(state.velocities[index]))
            throw std::domain_error("nonfinite cross nodal velocity at " + std::to_string(index));
    }
}
}
