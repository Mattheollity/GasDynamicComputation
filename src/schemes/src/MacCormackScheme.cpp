#include "MacCormackScheme.hpp"
#include "Boundary.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

namespace cfd {
namespace {
Conservative get(const SimulationState& s,int i) {
    return {s.density[i],s.momentum[i],s.energy[i]};
}
void put(SimulationState& s,int i,Conservative q) {
    s.density[i]=q.density; s.momentum[i]=q.momentum; s.energy[i]=q.energy;
}
Conservative difference(Conservative a,Conservative b,double factor) {
    return {factor*(a.density-b.density),factor*(a.momentum-b.momentum),
            factor*(a.energy-b.energy)};
}
Conservative add(Conservative a,Conservative b) {
    return {a.density+b.density,a.momentum+b.momentum,a.energy+b.energy};
}
}
// CHECK: MACCORMACK_STEP
void MacCormackScheme::evaluate(Step& step) const {
    auto& state=step.state;
    const auto& mesh=step.mesh;
    const int n=mesh.cells();
    if (!step.boundary || mesh.ghost()<2)
        throw std::invalid_argument("MacCormack requires a boundary and two ghost cells");
    const int direction=alternate_ && step.index%2 ? -1 : 1;
    const double r=step.dt/mesh.dx();
    std::vector<Conservative> old(n+2), flux(n+2), diffusion(n+1);
    std::vector<double> pressure(n+4);
    for (int i=-2;i<n+2;++i) {
        const auto q=get(state,i);
        const auto p=physics_.primitive(q);
        pressure[i+2]=p.pressure;
        if (i>=-1 && i<=n) {
            old[i+1]=q;
            flux[i+1]=physics_.flux(p);
        }
    }
    // CHECK: MACCORMACK_VISC
    // (23.17)-(23.18): the pressure sensor and diffusion use the old layer.
    if (kappa_!=0) {
        std::vector<double> sensor(n+2);
        for (int i=-1;i<=n;++i)
            sensor[i+1]=std::abs(pressure[i+3]-2*pressure[i+2]+pressure[i+1])/
                        (pressure[i+3]+2*pressure[i+2]+pressure[i+1]);
        for (int i=0;i<=n;++i) {
            const double epsilon=std::min(kappa_*std::max(sensor[i],sensor[i+1]),0.25);
            diffusion[i]=difference(old[i+1],old[i],epsilon);
        }
    }
    for (int i=0;i<n;++i)
        put(state,i,add(old[i+1],difference(flux[i+1],flux[i+1+direction],r*direction)));
    step.boundary->apply(state,mesh);
    for (int i=-1;i<=n;++i)
        flux[i+1]=physics_.flux(physics_.primitive(get(state,i)));
    for (int i=0;i<n;++i) {
        const auto corrected=add(get(state,i),
            difference(flux[i+1-direction],flux[i+1],r*direction));
        auto next=add(old[i+1],corrected);
        next={0.5*next.density,0.5*next.momentum,0.5*next.energy};
        if (kappa_!=0) next=add(next,difference(diffusion[i+1],diffusion[i],1));
        put(state,i,next);
    }
}
}
