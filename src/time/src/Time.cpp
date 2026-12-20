#include <cfd/time/Time.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace cfd {
Time::Time(std::string method) : method_(std::move(method)) {
    if (method_ != "euler" && method_ != "ssprk2" && method_ != "cross") throw std::invalid_argument("unknown time integrator");
}

double Time::stepSize(const SimulationState& state, const Mesh& mesh,
    const Physics& physics, double cfl, double remaining) const {
    if (!std::isfinite(cfl) || cfl <= 0.0 || !std::isfinite(remaining) || remaining <= 0.0)
        throw std::invalid_argument("invalid CFL or remaining time");
    double maximum = 0.0;
    for (std::size_t index = mesh.first(); index < mesh.end(); ++index) {
        const Primitive gas = physics.primitive(state.get(index));
        maximum = std::max(maximum, std::abs(gas.velocity) + physics.soundSpeed(gas));
    }
    if (maximum <= 0.0) throw std::domain_error("zero signal speed");
    return std::min(remaining, cfl * mesh.dx() / maximum);
}

std::vector<TimeStage> Time::stages() const {
    if (method_ == "cross") throw std::invalid_argument("cross integrator uses staggered data");
    if (method_ == "euler") return {{0.0, 1.0, 1.0}};
    return {{0.0, 1.0, 1.0}, {0.5, 0.5, 0.5}};
}

SimulationState Time::advance(const SimulationState& base, const SimulationState& current,
    const std::vector<Conservative>& derivative, const Mesh& mesh, double dt,
    TimeStage stage) const {
    SimulationState next = current;
    for (std::size_t index = mesh.first(); index < mesh.end(); ++index)
        next.set(index, stage.baseWeight * base.get(index)
            + stage.currentWeight * current.get(index)
            + (stage.derivativeWeight * dt) * derivative.at(index));
    next.time = base.time + dt;
    return next;
}
}
