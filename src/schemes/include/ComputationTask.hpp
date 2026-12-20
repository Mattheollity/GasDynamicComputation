#pragma once
#include "Mesh.hpp"
#include "Physics.hpp"
#include "SolveParameters.hpp"
namespace cfd {
struct ComputationTask {
    Mesh& mesh;
    SimulationState& state;
    SolveParameters parameters;
};
}
