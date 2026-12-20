#include "PeriodicBoundary.hpp"
namespace cfd {
void PeriodicBoundary::apply(SimulationState& state,const Mesh& mesh) const {
    const int n=mesh.cells();
    for(int j=1;j<=mesh.ghost();++j) {
        state.density[-j]=state.density[n-j];
        state.density[n+j-1]=state.density[j-1];
        state.momentum[-j]=state.momentum[n-j];
        state.momentum[n+j-1]=state.momentum[j-1];
        state.energy[-j]=state.energy[n-j];
        state.energy[n+j-1]=state.energy[j-1];
    }
}
}
