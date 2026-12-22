#include "ExactRiemann.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>

namespace {
double velocityChange(cfd::Primitive q,double p,double gamma) {
    const double a=std::sqrt(gamma*q.pressure/q.density);
    if (p<=q.pressure)
        return 2*a/(gamma-1)*(std::pow(p/q.pressure,(gamma-1)/(2*gamma))-1);
    return (p-q.pressure)*std::sqrt(2/((gamma+1)*q.density)/
            (p+(gamma-1)/(gamma+1)*q.pressure));
}
}
int main() {
    cfd::Physics physics(1.4);
    cfd::ExactRiemann solver(physics);
    // Initial data of §22.9. Check both matching velocities and each
    // Hugoniot/isentropic density relation, independent of the iteration.
    const std::array<std::pair<cfd::Primitive,cfd::Primitive>,5> tests{{
        {{1,.75,1},{.125,0,.1}},{{1,-2,.4},{1,2,.4}},
        {{1,0,1000},{1,0,.01}},{{5.99924,19.5975,460.894},{5.99242,-6.19633,46.095}},
        {{1,-19.59745,1000},{1,-19.59745,.01}}
    }};
    for (const auto& test:tests) {
        const auto s=solver.solve(test.first,test.second);
        const double p=s.pressure,u=s.velocity;
        if (!(p>0) || std::abs(u-(test.first.velocity-velocityChange(test.first,p,1.4)))>1e-7 ||
            std::abs(u-(test.second.velocity+velocityChange(test.second,p,1.4)))>1e-7) return 1;
        const auto check=[&](cfd::Primitive q,double rho) {
            if (!(rho>0)) return false;
            if (p<=q.pressure) return std::abs(p/q.pressure-std::pow(rho/q.density,1.4))<1e-7;
            const double e=p/(.4*rho),e0=q.pressure/(.4*q.density);
            return std::abs(e-e0+.5*(p+q.pressure)*(1/rho-1/q.density))<1e-7*std::max(1.0,e0);
        };
        if (!check(test.first,s.density.first) || !check(test.second,s.density.second)) return 2;
    }
}
