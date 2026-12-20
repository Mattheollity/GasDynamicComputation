#include <cfd/schemes/Schemes.hpp>
#include "CrossScheme.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace cfd {
Schemes::Schemes(std::string method) : method_(std::move(method)) {
    if (method_ != "godunov" && method_ != "gk" && method_ != "gkr" && method_ != "vnr")
        throw std::invalid_argument("scheme must be godunov, gk, gkr or vnr");
}
CrossSpatial Schemes::evaluateCross(const CrossState& state, const Physics& physics,
    double linearViscosity, double quadraticViscosity, const std::string& boundary) const {
    if (method_ != "vnr") throw std::invalid_argument("cross scheme is not selected");
    return CrossScheme().evaluate(state, physics, linearViscosity, quadraticViscosity, boundary);
}
std::size_t Schemes::fallbackCount() const { return fallbackCount_; }
std::string Schemes::method() const { return method_; }

double Schemes::minmod(double left, double right) {
    if (left * right <= 0.0) return 0.0;
    return std::copysign(std::min(std::abs(left), std::abs(right)), left);
}

Primitive Schemes::limited(Primitive left, Primitive center, Primitive right) {
    return {minmod(center.density - left.density, right.density - center.density),
        minmod(center.velocity - left.velocity, right.velocity - center.velocity),
        minmod(center.pressure - left.pressure, right.pressure - center.pressure)};
}

Schemes::Profiles Schemes::states(const SimulationState& state, const Physics& physics) const {
    Profiles result(state.size());
    for (std::size_t index = 0; index < state.size(); ++index)
        result[index] = physics.primitive(state.get(index));
    return result;
}

Schemes::Gradients Schemes::gradients(const Profiles& states) const {
    Gradients result{Profiles(states.size())};
    if (method_ == "godunov") return result;
    for (std::size_t index = 1; index + 1 < states.size(); ++index)
        result.values[index] = limited(states[index - 1], states[index], states[index + 1]);
    return result;
}

Primitive Schemes::reconstructed(Primitive center, Primitive slope, double factor,
    const Physics& physics, std::size_t& fallback) const {
    Primitive result{center.density + factor * slope.density,
        center.velocity + factor * slope.velocity, center.pressure + factor * slope.pressure};
    if (physics.positive(result)) return result;
    ++fallback;
    return center;
}

Schemes::Profiles Schemes::predicted(const Profiles& input, const Gradients& slopes,
    const Mesh& mesh, const Physics& physics, double dt) {
    if (method_ != "gkr") return input;
    Profiles result = input;
    for (std::size_t index = 1; index + 1 < mesh.total(); ++index) {
        std::size_t localFallback = 0;
        const Primitive left = reconstructed(input[index], slopes.values[index], -0.5,
            physics, localFallback);
        const Primitive right = reconstructed(input[index], slopes.values[index], 0.5,
            physics, localFallback);
        const Conservative predictor = physics.conserve(input[index])
            - (0.5 * dt / mesh.dx()) * (physics.flux(right) - physics.flux(left));
        try { result[index] = physics.primitive(predictor); }
        catch (const std::domain_error&) { result[index] = input[index]; ++fallbackCount_; }
        fallbackCount_ += localFallback;
    }
    return result;
}

Conservative Schemes::faceFlux(const Profiles& original, const Profiles& centers,
    const Gradients& slopes, std::size_t index, const Physics& physics,
    const Riemann& riemann, std::size_t& fallback) const {
    const Primitive left = reconstructed(centers[index], slopes.values[index], 0.5, physics, fallback);
    const Primitive right = reconstructed(centers[index + 1], slopes.values[index + 1], -0.5,
        physics, fallback);
    if (method_ != "gkr") return riemann.interfaceFlux(left, right);
    if (!physics.positive(left) || !physics.positive(right))
        return riemann.interfaceFlux(original[index], original[index + 1]);
    return riemann.interfaceFlux(left, right);
}

std::vector<Conservative> Schemes::evaluate(const SimulationState& state, const Mesh& mesh,
    const Physics& physics, const Riemann& riemann, double dt) {
    if (method_ == "vnr") throw std::invalid_argument("VNR requires Lagrangian state");
    const Profiles original = states(state, physics);
    const Gradients slopes = gradients(original);
    const Profiles centers = predicted(original, slopes, mesh, physics, dt);
    std::vector<Conservative> flux(mesh.total());
    std::vector<std::size_t> fallback(mesh.total());
    const std::ptrdiff_t faceCount = static_cast<std::ptrdiff_t>(mesh.end());
#ifdef CFD_OPENMP
#pragma omp parallel for
#endif
    for (std::ptrdiff_t index = static_cast<std::ptrdiff_t>(mesh.first()) - 1; index < faceCount; ++index)
        flux[static_cast<std::size_t>(index)] = faceFlux(original, centers, slopes,
            static_cast<std::size_t>(index), physics, riemann, fallback[static_cast<std::size_t>(index)]);
    std::vector<Conservative> result(mesh.total());
    for (std::size_t index = mesh.first(); index < mesh.end(); ++index)
        result[index] = (1.0 / mesh.dx()) * (flux[index - 1] - flux[index]);
    for (const std::size_t count : fallback) fallbackCount_ += count;
    return result;
}
}
