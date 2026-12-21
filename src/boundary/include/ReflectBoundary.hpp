#pragma once
#include "Boundary.hpp"

namespace cfd {
class ReflectBoundary final : public Boundary {
public:
    void apply(SimulationState& state, const Mesh& mesh) const override;
};
}
