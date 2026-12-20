#include <cfd/boundary/Boundary.hpp>
#include <stdexcept>
#include <utility>

namespace cfd {
Boundary::Boundary(std::string type) : type_(std::move(type)) {
    if (type_ != "outflow" && type_ != "periodic" && type_ != "reflect")
        throw std::invalid_argument("boundary must be outflow, periodic or reflect");
}
Conservative Boundary::value(const SimulationState& state, const Mesh&,
    std::size_t source, bool flip) const {
    Conservative result = state.get(source);
    if (flip) result.momentum = -result.momentum;
    return result;
}
void Boundary::apply(SimulationState& state, const Mesh& mesh) const {
    const std::size_t first = mesh.first();
    const std::size_t end = mesh.end();
    for (std::size_t step = 0; step < mesh.ghost(); ++step) {
        const std::size_t leftSource = type_ == "periodic" ? end - 1 - step
            : type_ == "reflect" ? first + step : first;
        const std::size_t rightSource = type_ == "periodic" ? first + step
            : type_ == "reflect" ? end - 1 - step : end - 1;
        state.set(first - 1 - step, value(state, mesh, leftSource, type_ == "reflect"));
        state.set(end + step, value(state, mesh, rightSource, type_ == "reflect"));
    }
}
}
