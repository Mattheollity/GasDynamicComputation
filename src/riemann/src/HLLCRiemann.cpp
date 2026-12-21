#include "HLLCRiemann.hpp"
#include "EulerCharacteristics.hpp"
#include <algorithm>
#include <cmath>

namespace cfd {
// CHECK: RIEMANN_HLLC
Conservative HLLCRiemann::interfaceFlux(Primitive left, Primitive right) const {
    // (19.5), Einfeldt estimates. Only one star state is needed (20.6).
    const EulerCharacteristics roe(left, right, physics_.gamma());
    const double sl = std::min(left.velocity-physics_.soundSpeed(left), roe.velocity-roe.sound);
    const double sr = std::max(right.velocity+physics_.soundSpeed(right), roe.velocity+roe.sound);
    if (sl >= 0) return physics_.flux(left);
    if (sr <= 0) return physics_.flux(right);

    const double ml = left.density*(sl-left.velocity);
    const double mr = right.density*(sr-right.velocity);
    const double contact = (right.pressure-left.pressure+ml*left.velocity-mr*right.velocity)/(ml-mr);
    const Primitive gas = contact >= 0 ? left : right;
    const double speed = contact >= 0 ? sl : sr;
    const double mass = contact >= 0 ? ml : mr;
    const Conservative q = physics_.conserve(gas);
    const double rhoStar = mass/(speed-contact);
    const double eStar = q.energy/gas.density+
        (contact-gas.velocity)*(contact+gas.pressure/mass);
    const Conservative star{rhoStar, rhoStar*contact, rhoStar*eStar};
    return {q.momentum+speed*(star.density-q.density),
            q.momentum*gas.velocity+gas.pressure+speed*(star.momentum-q.momentum),
            (q.energy+gas.pressure)*gas.velocity+speed*(star.energy-q.energy)};
}
}
