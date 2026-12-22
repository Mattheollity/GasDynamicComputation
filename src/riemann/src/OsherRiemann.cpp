#include "OsherRiemann.hpp"
#include <cmath>
#include <stdexcept>

namespace cfd {
// CHECK: RIEMANN_OSHER
Conservative OsherRiemann::interfaceFlux(Primitive l,Primitive r) const {
    const double g=physics_.gamma(),al=physics_.soundSpeed(l),ar=physics_.soundSpeed(r);
    const double z=(g-1)/(2*g);
    const double base=(al+ar-(g-1)*(r.velocity-l.velocity)/2)/
        (al/std::pow(l.pressure,z)+ar/std::pow(r.pressure,z));
    if (base<=0) throw std::domain_error("Osher path contains vacuum");
    const double p=std::pow(base,1/z);
    const double aa=al*std::pow(p/l.pressure,z),ab=ar*std::pow(p/r.pressure,z);
    const double u=l.velocity+2*(al-aa)/(g-1);
    const Primitive a{l.density*std::pow(p/l.pressure,1/g),u,p};
    const Primitive b{r.density*std::pow(p/r.pressure,1/g),u,p};
    Conservative result=physics_.flux(l);
    const auto add=[&](Primitive from,Primitive to) {
        const auto f=physics_.flux(from),h=physics_.flux(to);
        result.density+=h.density-f.density;
        result.momentum+=h.momentum-f.momentum;
        result.energy+=h.energy-f.energy;
    };
    const auto sonic=[&](Primitive q,double sound,double sonicSound,int sign) {
        const double density=q.density*std::pow(sonicSound/sound,2/(g-1));
        return Primitive{density,sign*sonicSound,q.pressure*std::pow(density/q.density,g)};
    };
    // Negative-speed portion of each arc: integral is the flux difference.
    const auto arc=[&](Primitive from,Primitive to,double lf,double lt,Primitive zero) {
        if (lf<0 && lt<0) add(from,to);
        else if (lf<0) add(from,zero);
        else if (lt<0) add(zero,to);
    };
    const double sl=l.velocity-al,sa=u-aa,sb=u+ab,sr=r.velocity+ar;
    Primitive zero{};
    if ((sl<0)!=(sa<0))
        zero=sonic(l,al,((g-1)*l.velocity+2*al)/(g+1),1);
    arc(l,a,sl,sa,zero);
    if (u<0) add(a,b);
    if ((sb<0)!=(sr<0))
        zero=sonic(r,ar,(2*ar-(g-1)*r.velocity)/(g+1),-1);
    arc(b,r,sb,sr,zero);
    return result;
}
}
