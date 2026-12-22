#include "EulerCharacteristics.hpp"
#include <cmath>

namespace cfd {
EulerCharacteristics::EulerCharacteristics(Primitive left, Primitive right, double gamma) {
    const double rL = std::sqrt(left.density), rR = std::sqrt(right.density);
    const double hL = gamma/(gamma-1)*left.pressure/left.density + 0.5*left.velocity*left.velocity;
    const double hR = gamma/(gamma-1)*right.pressure/right.density + 0.5*right.velocity*right.velocity;
    velocity = (rL*left.velocity+rR*right.velocity)/(rL+rR);
    enthalpy = (rL*hL+rR*hR)/(rL+rR);
    sound = std::sqrt((gamma-1)*(enthalpy-0.5*velocity*velocity));
}

// CHECK: CHAR_VARS
Conservative EulerCharacteristics::project(Conservative q) const {
    const double acoustic = (q.energy-velocity*q.momentum+0.5*velocity*velocity*q.density)
                            /(enthalpy-0.5*velocity*velocity);
    const double difference = (q.momentum-velocity*q.density)/sound;
    return {0.5*(acoustic-difference), q.density-acoustic, 0.5*(acoustic+difference)};
}

Conservative EulerCharacteristics::restore(Conservative w) const {
    const double acoustic = w.density+w.energy;
    const double rho = acoustic+w.momentum;
    const double difference = w.energy-w.density;
    return {rho, velocity*rho+sound*difference,
            enthalpy*acoustic+0.5*velocity*velocity*w.momentum+velocity*sound*difference};
}
}
