#pragma once
#include "Boundary.hpp"

namespace cfd {
class OutflowBoundary final : public Boundary {
public:
    void apply(SimulationState& state, const Mesh& mesh) const override;
};
}
