#pragma once
#include "Mesh.hpp"
#include "Physics.hpp"
namespace cfd {
struct Step {
    Mesh& mesh;
    SimulationState& state;
    double dt;
};
}
