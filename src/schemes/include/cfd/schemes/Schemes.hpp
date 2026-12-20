#pragma once
#include <cfd/physics/Physics.hpp>
#include <cfd/mesh/Mesh.hpp>
#include <cfd/riemann/Riemann.hpp>
#include <cstddef>
#include <string>
#include <vector>

namespace cfd {
class Schemes {
public:
    explicit Schemes(std::string method);
    std::vector<Conservative> evaluate(const SimulationState& state, const Mesh& mesh,
        const Physics& physics, const Riemann& riemann, double dt);
    CrossSpatial evaluateCross(const CrossState& state, const Physics& physics,
        double linearViscosity, double quadraticViscosity, const std::string& boundary) const;
    std::size_t fallbackCount() const;
    std::string method() const;
private:
    using Profiles = std::vector<Primitive>;
    struct Gradients { Profiles values; };
    static double minmod(double left, double right);
    static Primitive limited(Primitive left, Primitive center, Primitive right);
    Gradients gradients(const Profiles& states) const;
    Profiles states(const SimulationState& state, const Physics& physics) const;
    Profiles predicted(const Profiles& input, const Gradients& slopes,
        const Mesh& mesh, const Physics& physics, double dt);
    Primitive reconstructed(Primitive center, Primitive slope, double factor,
        const Physics& physics, std::size_t& fallback) const;
    Conservative faceFlux(const Profiles& original, const Profiles& centers,
        const Gradients& slopes, std::size_t index, const Physics& physics,
        const Riemann& riemann, std::size_t& fallback) const;
    std::string method_;
    std::size_t fallbackCount_ = 0;
};
}
