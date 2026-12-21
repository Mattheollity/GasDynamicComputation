#include "EulerSchemeInternal.hpp"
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
    if(method!=0) {
        for(int i=-g+1;i<n+g-1;++i) slopes[at(i)]=slope(original[at(i-1)],original[at(i)],original[at(i+1)]);
    }
    if(method==5) {
        // MacCormack with a local smoothness switch. Near discontinuities use
        // monotone first-order Riemann fluxes instead of the dispersive corrector.
        std::vector<Conservative> old(n+2*g), predicted(n+2*g);
        for(int i=-g;i<n+g;++i) {
            old[at(i)]=physics.conserve(original[at(i)]);
            predicted[at(i)]=old[at(i)];
        }
        // Conservative low-order reference update, used wherever the
        // predictor/corrector would violate positivity or cross a shock.
        std::vector<Conservative> lowFlux(n+1), low(n);
        for(int i=0;i<=n;++i)
            lowFlux[i]=riemann.interfaceFlux(original[at(i-1)],original[at(i)]);
        for(int i=0;i<n;++i) {
            const double r=step.dt/mesh.dx(i);
            low[i]={old[at(i)].density-r*(lowFlux[i+1].density-lowFlux[i].density),
                    old[at(i)].momentum-r*(lowFlux[i+1].momentum-lowFlux[i].momentum),
                    old[at(i)].energy-r*(lowFlux[i+1].energy-lowFlux[i].energy)};
            physics.primitive(low[i]);
        }
        std::vector<bool> troubled(n,false);
        for(int i=0;i<n;++i) {
            const double p0=original[at(i)].pressure;
            const double pL=original[at(i-1)].pressure;
            const double pR=original[at(i+1)].pressure;
            const double rho=original[at(i)].density;
            const double dr=std::max(std::abs(original[at(i-1)].density-rho),
                                     std::abs(original[at(i+1)].density-rho));
            troubled[i]=(std::max(std::abs(pL-p0),std::abs(pR-p0)) >
                          0.05*std::max({pL,p0,pR})) || dr > 0.05*rho;
            const auto fl=physics.flux(original[at(i)]),fr=physics.flux(original[at(i+1)]);
            const double r=step.dt/mesh.dx(i);
            predicted[at(i)]={old[at(i)].density-r*(fr.density-fl.density),
                old[at(i)].momentum-r*(fr.momentum-fl.momentum),
                old[at(i)].energy-r*(fr.energy-fl.energy)};
            try {physics.primitive(predicted[at(i)]);}
            catch(const std::domain_error&) {troubled[i]=true;predicted[at(i)]=old[at(i)];}
        }
        std::vector<Conservative> next(n);
        for(int i=0;i<n;++i) {
            const auto fl=physics.flux(i==0 ? original[at(i-1)] : physics.primitive(predicted[at(i-1)]));
            const auto fr=physics.flux(physics.primitive(predicted[at(i)]));
            const double r=0.5*step.dt/mesh.dx(i);
            const auto& u=old[at(i)]; const auto& v=predicted[at(i)];
            const Conservative candidate{0.5*(u.density+v.density)-r*(fr.density-fl.density),
                0.5*(u.momentum+v.momentum)-r*(fr.momentum-fl.momentum),
                0.5*(u.energy+v.energy)-r*(fr.energy-fl.energy)};
            next[i]=low[i];
            if(!troubled[i] && !(i>0 && troubled[i-1]) && !(i+1<n && troubled[i+1])) {
                try {physics.primitive(candidate);next[i]=candidate;}
                catch(const std::domain_error&) {}
            }
        }
        for(int i=0;i<n;++i) {
            state.density[i]=next[i].density;
            state.momentum[i]=next[i].momentum;
            state.energy[i]=next[i].energy;
        }
        return;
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
