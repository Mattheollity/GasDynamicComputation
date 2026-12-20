#include "ReflectBoundary.hpp"
namespace cfd {
void ReflectBoundary::apply(SimulationState& state,const Mesh& mesh) const {
    const int n=mesh.cells();
    for(int j=1;j<=mesh.ghost();++j) {
        state.density[-j]=state.density[j-1];
        state.density[n+j-1]=state.density[n-j];
        state.momentum[-j]=-state.momentum[j-1];
        state.momentum[n+j-1]=-state.momentum[n-j];
        state.energy[-j]=state.energy[j-1];
        state.energy[n+j-1]=state.energy[n-j];
    }
}
}
