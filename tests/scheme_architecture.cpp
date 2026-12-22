#include "GodunovScheme.hpp"
#include "GodunovKolganScheme.hpp"
#include "GodunovKolganRodionovScheme.hpp"
#include "CrossScheme.hpp"
#include "RegularMesh.hpp"
#include "ExactRiemann.hpp"
#include <cmath>
#include <stdexcept>
struct Counter : cfd::Output {
    int count=0;
    void write(const cfd::Mesh&,const cfd::SimulationState&) override { ++count; }
};
int main() {
    cfd::Physics physics(1.4);
    cfd::ExactRiemann riemann(physics);
    cfd::RegularMesh mesh(0,1,20,2);
    cfd::SimulationState state(20,2,false);
    for(int i=-2;i<22;++i) {
        state.density[i]=1;
        state.momentum[i]=0;
        state.energy[i]=2.5;
    }
    cfd::GodunovScheme scheme(physics,riemann);
    cfd::Step step{mesh,state,0.001};
    scheme.evaluate(step);
    if(std::abs(state.density[0]-1)>1e-12 || state.time!=0) return 1;
    Counter counter;
    cfd::SolveParameters params;
    params.startTime=0.2;
    params.endTime=0.21;
    params.maxDt=0.002;
    params.output=&counter;
    cfd::ComputationTask task{mesh, state, params};
    std::size_t steps=scheme.solve(task);
    if(steps==0 || counter.count!=2 || std::abs(state.time-0.21)>1e-12) return 2;
    return 0;
}
