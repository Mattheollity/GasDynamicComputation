#include "SimulationStepper.hpp"
#include <stdexcept>
#include <string>

namespace cfd {
SimulationStepper::SimulationStepper(const Mesh& mesh, const Physics& physics,
    const Riemann& riemann, Schemes& schemes, const Time& time,
    const Boundary& boundary, const Parallel& parallel)
    : mesh_(mesh), physics_(physics), riemann_(riemann), schemes_(schemes),
      time_(time), boundary_(boundary), parallel_(parallel) {}

void SimulationStepper::prepare(SimulationState& state) const {
    parallel_.exchange(state, mesh_);
    boundary_.apply(state, mesh_);
}
void SimulationStepper::verify(const SimulationState& state) const {
    for (std::size_t index = mesh_.first(); index < mesh_.end(); ++index) {
        try { physics_.primitive(state.get(index)); }
        catch (const std::exception& error) {
            throw std::runtime_error("destroyed state at cell "
                + std::to_string(index - mesh_.first()) + ": " + error.what());
        }
    }
}
void SimulationStepper::step(SimulationState& state, double cfl, double remaining) const {
    prepare(state);
    const double dt = parallel_.minimum(time_.stepSize(state, mesh_, physics_, cfl, remaining));
    const SimulationState base = state;
    SimulationState current = state;
    for (const TimeStage stage : time_.stages()) {
        prepare(current);
        const auto derivative = schemes_.evaluate(current, mesh_, physics_, riemann_, dt);
        current = time_.advance(base, current, derivative, mesh_, dt, stage);
        verify(current);
    }
    prepare(current);
    state = std::move(current);
}
}

namespace cfd {
void SimulationStepper::stepCross(CrossState& state, double cfl, double remaining,
    double linearViscosity, double quadraticViscosity, const std::string& boundary) const {
    const double dt = parallel_.minimum(time_.crossStepSize(state, physics_, cfl,
        remaining, linearViscosity, quadraticViscosity));
    const CrossSpatial oldSpatial = schemes_.evaluateCross(state, physics_,
        linearViscosity, quadraticViscosity, boundary);
    CrossState next = time_.crossPredict(state, oldSpatial, dt, physics_.gamma(), boundary == "reflect");
    const CrossSpatial newSpatial = schemes_.evaluateCross(next, physics_,
        linearViscosity, quadraticViscosity, boundary);
    time_.crossCorrect(next, newSpatial, dt, boundary == "reflect");
    state = std::move(next);
}
}
