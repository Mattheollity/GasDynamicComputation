#pragma once
#include <Physics.hpp>
#include <Mesh.hpp>

namespace cfd {
class Boundary {
public:
    virtual ~Boundary() = default;
    virtual void apply(SimulationState& state, const Mesh& mesh) const = 0;
};
}
