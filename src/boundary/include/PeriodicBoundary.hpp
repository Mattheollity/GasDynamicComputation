#pragma once
#include "Boundary.hpp"

namespace cfd {
class PeriodicBoundary final : public Boundary {
public:
    void apply(SimulationState& state, const Mesh& mesh) const override;
};
}
