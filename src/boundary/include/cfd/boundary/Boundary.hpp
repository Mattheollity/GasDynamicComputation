#pragma once
#include <cfd/physics/Physics.hpp>
#include <cfd/mesh/Mesh.hpp>
#include <string>

namespace cfd {
class Boundary {
public:
    explicit Boundary(std::string type);
    void apply(SimulationState& state, const Mesh& mesh) const;
private:
    Conservative value(const SimulationState& state, const Mesh& mesh,
        std::size_t source, bool flip) const;
    std::string type_;
};
}
