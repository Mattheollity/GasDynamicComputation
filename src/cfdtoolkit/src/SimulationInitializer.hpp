#pragma once
#include "Initial.hpp"
#include "Mesh.hpp"
#include "Physics.hpp"
namespace cfd {
class SimulationInitializer {
public:
    SimulationState create(const Initial& initial,const Mesh& mesh,const Physics& physics) const;
    SimulationState createLagrangian(const Initial& initial,const Mesh& mesh,const Physics& physics) const;
};
}
