#include "EulerSchemeInternal.hpp"
#include "SemenovReconstruction.hpp"
#include "PeriodicBoundary.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
namespace cfd { namespace detail {
namespace {
double minmod(double a, double b) {
    return a*b <= 0 ? 0 : std::copysign(std::min(std::abs(a), std::abs(b)), a);
}
// CHECK: KOLGAN_RECON
Primitive slope(Primitive a, Primitive b, Primitive c) {
    return {minmod(b.density-a.density,c.density-b.density),
        minmod(b.velocity-a.velocity,c.velocity-b.velocity),
        minmod(b.pressure-a.pressure,c.pressure-b.pressure)};
}
Primitive reconstruct(Primitive c, Primitive s, double sign, const Physics& physics) {
    Primitive p{c.density+sign*s.density,c.velocity+sign*s.velocity,c.pressure+sign*s.pressure};
    return physics.positive(p) ? p : c;
}

}
void evaluateEuler(Step& step, const Physics& physics, const Riemann& riemann, int method) {
    Mesh& mesh = step.mesh;
    SimulationState& state = step.state;
    if (mesh.ghost() < 1) throw std::invalid_argument("insufficient ghost cells");
    const int n=mesh.cells(), g=mesh.ghost();
    std::vector<Primitive> original(n+2*g), centers(n+2*g), slopes(n+2*g);
    auto at=[g](int i){return static_cast<std::size_t>(i+g);};
    for(int i=-g;i<n+g;++i) original[at(i)]=physics.primitive({state.density[i],state.momentum[i],state.energy[i]});
    centers=original;
    if(method==3) {
        const bool periodic=dynamic_cast<const PeriodicBoundary*>(step.boundary)!=nullptr;
        const int first=periodic ? 0 : -g, count=periodic ? n : n+2*g;
        std::vector<double> rho(count),u(count),p(count);
        for (int j=0;j<count;++j) {
            const auto v=original[at(first+j)];
            rho[j]=v.density;u[j]=v.velocity;p[j]=v.pressure;
        }
        const auto sr=semenovSlopes(rho,periodic,"minmod",false);
        const auto su=semenovSlopes(u,periodic,"minmod",false);
        const auto sp=semenovSlopes(p,periodic,"minmod",false);
        for (int i=-g;i<n+g;++i) {
            const int j=periodic ? (i+n)%n : i-first;
            slopes[at(i)]={sr.values[j],su.values[j],sp.values[j]};
        }
    } else if(method!=0) {
        for(int i=-g+1;i<n+g-1;++i) slopes[at(i)]=slope(original[at(i-1)],original[at(i)],original[at(i+1)]);
    }
    // CHECK: GKR_PREDICTOR
    if(method==2) {
        for(int i=0;i<n;++i) {
            Primitive left=reconstruct(original[at(i)],slopes[at(i)],-0.5,physics);
            Primitive right=reconstruct(original[at(i)],slopes[at(i)],0.5,physics);
            const Conservative u=physics.conserve(original[at(i)]),fl=physics.flux(left),fr=physics.flux(right);
            double f=0.5*step.dt/mesh.dx(i);
            try {centers[at(i)]=physics.primitive({u.density-f*(fr.density-fl.density),
                u.momentum-f*(fr.momentum-fl.momentum),u.energy-f*(fr.energy-fl.energy)});}
            catch(const std::domain_error&) {centers[at(i)]=original[at(i)];}
        }
    }
    std::vector<Conservative> flux(n+1);
    for(int i=0;i<=n;++i) {
        Primitive left=reconstruct(centers[at(i-1)],slopes[at(i-1)],0.5,physics);
        Primitive right=reconstruct(centers[at(i)],slopes[at(i)],-0.5,physics);
        flux[static_cast<std::size_t>(i)]=riemann.interfaceFlux(left,right);
    }
    for(int i=0;i<n;++i) {
        const double factor=step.dt/mesh.dx(i);
        state.density[i]-=factor*(flux[i+1].density-flux[i].density);
        state.momentum[i]-=factor*(flux[i+1].momentum-flux[i].momentum);
        state.energy[i]-=factor*(flux[i+1].energy-flux[i].energy);
    }
}
}}
