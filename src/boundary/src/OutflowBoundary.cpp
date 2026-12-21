#include "OutflowBoundary.hpp"
namespace cfd {
void OutflowBoundary::apply(SimulationState& state,const Mesh& mesh) const {
    const int n=mesh.cells();
    for(int j=1;j<=mesh.ghost();++j) {
        state.density[-j]=state.density[0];
        state.density[n+j-1]=state.density[n-1];
        state.momentum[-j]=state.momentum[0];
        state.momentum[n+j-1]=state.momentum[n-1];
        state.energy[-j]=state.energy[0];
        state.energy[n+j-1]=state.energy[n-1];
    }
}
}
