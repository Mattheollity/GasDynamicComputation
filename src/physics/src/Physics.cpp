#include <Physics.hpp>
#include <cmath>
#include <stdexcept>

namespace cfd {
SimulationState::SimulationState(int cells, int ghost, bool lagrangian) {
    if (cells <= 0 || ghost < 0)
        throw std::invalid_argument("invalid mesh dimensions");
    if (lagrangian) {
        velocity = IndexedArray(cells + 1, ghost);
        mass = IndexedArray(cells, ghost);
        internalEnergy = IndexedArray(cells, ghost);
    } else {
        density = IndexedArray(cells, ghost);
        momentum = IndexedArray(cells, ghost);
        energy = IndexedArray(cells, ghost);
    }
}

SimulationState::SimulationState(std::size_t count) {
    if (count != 0) {
        density = IndexedArray(static_cast<int>(count), 0);
        momentum = IndexedArray(static_cast<int>(count), 0);
        energy = IndexedArray(static_cast<int>(count), 0);
    }
}

std::size_t SimulationState::size() const { return density.size(); }

Conservative SimulationState::get(std::size_t index) const {
    return {density.at(index), momentum.at(index), energy.at(index)};
}

void SimulationState::set(std::size_t index, Conservative value) {
    density.at(index) = value.density;
    momentum.at(index) = value.momentum;
    energy.at(index) = value.energy;
}

Physics::Physics(double gamma) : gamma_(gamma) {
    if (!std::isfinite(gamma) || gamma <= 1.0) throw std::invalid_argument("gamma must be greater than 1");
}

double Physics::gamma() const { return gamma_; }

bool Physics::positive(Primitive state) const {
    return std::isfinite(state.density) && std::isfinite(state.velocity)
        && std::isfinite(state.pressure) && state.density > 0.0 && state.pressure > 0.0;
}

double Physics::soundSpeed(Primitive state) const {
    if (!positive(state)) throw std::domain_error("nonpositive gas state");
    return std::sqrt(gamma_ * state.pressure / state.density);
}

double Physics::internalEnergy(Primitive state) const {
    if (!positive(state)) throw std::domain_error("nonpositive gas state");
    return state.pressure / ((gamma_ - 1.0) * state.density);
}

double Physics::entropy(Primitive state) const {
    if (!positive(state)) throw std::domain_error("nonpositive gas state");
    return state.pressure / std::pow(state.density, gamma_);
}

Conservative Physics::conserve(Primitive state) const {
    if (!positive(state)) throw std::domain_error("nonpositive gas state");
    return {state.density, state.density * state.velocity,
        state.pressure / (gamma_ - 1.0) + 0.5 * state.density * state.velocity * state.velocity};
}

Primitive Physics::primitive(Conservative state) const {
    if (!std::isfinite(state.density) || state.density <= 0.0) throw std::domain_error("nonpositive density");
    const double velocity = state.momentum / state.density;
    const double pressure = (gamma_ - 1.0) * (state.energy - 0.5 * state.momentum * velocity);
    Primitive result{state.density, velocity, pressure};
    if (!positive(result)) throw std::domain_error("nonpositive pressure or invalid state");
    return result;
}

Conservative Physics::flux(Primitive state) const {
    const Conservative conserved = conserve(state);
    return {conserved.momentum, conserved.momentum * state.velocity + state.pressure,
        (conserved.energy + state.pressure) * state.velocity};
}

}
