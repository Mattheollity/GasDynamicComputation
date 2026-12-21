#pragma once
#include "Mesh.hpp"
#include "Physics.hpp"
namespace cfd {
class Boundary;
struct Step {
    Mesh& mesh;
    SimulationState& state;
    double dt;
    const Boundary* boundary = nullptr;
    std::size_t index = 0;
    double previousDt = 0;
};
}
