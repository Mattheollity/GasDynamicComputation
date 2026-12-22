#include "RoeRiemann.hpp"
#include "HLLRiemann.hpp"
#include <algorithm>
#include <array>
#include <cmath>

namespace cfd {
namespace {
bool admissible(const Conservative& q) {
    return std::isfinite(q.density) && std::isfinite(q.momentum) &&
        std::isfinite(q.energy) && q.density > 0 &&
        q.energy - 0.5*q.momentum*q.momentum/q.density > 0;
}

// CHECK: ENTROPY_FIX
double absoluteSpeed(double lambda,double l,double r,bool fix) {
    const double delta=fix && r>l ? std::max({0.0,lambda-l,r-lambda}) : 0;
    return std::abs(lambda)<delta ? (lambda*lambda+delta*delta)/(2*delta) : std::abs(lambda);
}
}
// CHECK: RIEMANN_ROE
Conservative RoeRiemann::interfaceFlux(Primitive l,Primitive r) const {
    const auto ul=physics_.conserve(l),ur=physics_.conserve(r);
    const auto fl=physics_.flux(l),fr=physics_.flux(r);
    const double g=physics_.gamma(),wl=std::sqrt(l.density),wr=std::sqrt(r.density);
    const double u=(wl*l.velocity+wr*r.velocity)/(wl+wr);
    const double h=(wl*(ul.energy+l.pressure)/l.density+wr*(ur.energy+r.pressure)/r.density)/(wl+wr);
    const double a2=(g-1)*(h-u*u/2),a=std::sqrt(a2);
    const double rho=wl*wr,dp=r.pressure-l.pressure,du=r.velocity-l.velocity;
    const std::array<double,3> alpha{(dp-rho*a*du)/(2*a2),r.density-l.density-dp/a2,
                                    (dp+rho*a*du)/(2*a2)};
    const std::array<Conservative,3> vectors{{{1,u-a,h-u*a},{1,u,u*u/2},{1,u+a,h+u*a}}};
    // §17.10, (17.15): Roe's linearized intermediate states can have
    // negative density or pressure. Use the lecture's HLL flux on this
    // interface only; the raw Roe variants retain the original behavior.
    if (positivityFix_) {
        Conservative intermediate = ul;
        for (int k = 0; k < 2; ++k) {
            intermediate.density += alpha[k]*vectors[k].density;
            intermediate.momentum += alpha[k]*vectors[k].momentum;
            intermediate.energy += alpha[k]*vectors[k].energy;
            if (!admissible(intermediate)) {
                ++fallbackCount_;
                return HLLRiemann(physics_).interfaceFlux(l,r);
            }
        }
    }
    const double al=physics_.soundSpeed(l),ar=physics_.soundSpeed(r);
    const std::array<double,3> speed{absoluteSpeed(u-a,l.velocity-al,r.velocity-ar,entropyFix_),
        std::abs(u),absoluteSpeed(u+a,l.velocity+al,r.velocity+ar,entropyFix_)};
    Conservative f{(fl.density+fr.density)/2,(fl.momentum+fr.momentum)/2,(fl.energy+fr.energy)/2};
    for (int k=0;k<3;++k) {
        const double weight=0.5*alpha[k]*speed[k];
        f.density-=weight*vectors[k].density;
        f.momentum-=weight*vectors[k].momentum;
        f.energy-=weight*vectors[k].energy;
    }
    return f;
}
}
