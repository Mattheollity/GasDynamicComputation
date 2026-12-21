#include "HLLRiemann.hpp"
#include "EulerCharacteristics.hpp"
#include <algorithm>
namespace cfd {
HLLRiemann::HLLRiemann(const Physics& physics) : physics_(physics) {}
// CHECK: RIEMANN_HLL
Conservative HLLRiemann::interfaceFlux(Primitive left, Primitive right) const {
    const EulerCharacteristics roe(left,right,physics_.gamma());
    const double sLeft = std::min(left.velocity - physics_.soundSpeed(left),
        roe.velocity - roe.sound);
    const double sRight = std::max(roe.velocity + roe.sound,
        right.velocity + physics_.soundSpeed(right));
    if (sLeft >= 0.0) return physics_.flux(left);
    if (sRight <= 0.0) return physics_.flux(right);
    const Conservative fLeft = physics_.flux(left);
    const Conservative fRight = physics_.flux(right);
    const Conservative uLeft = physics_.conserve(left);
    const Conservative uRight = physics_.conserve(right);
    const double denominator = sRight - sLeft;
    return {
        (sRight * fLeft.density - sLeft * fRight.density + sLeft * sRight * (uRight.density - uLeft.density)) / denominator,
        (sRight * fLeft.momentum - sLeft * fRight.momentum + sLeft * sRight * (uRight.momentum - uLeft.momentum)) / denominator,
        (sRight * fLeft.energy - sLeft * fRight.energy + sLeft * sRight * (uRight.energy - uLeft.energy)) / denominator
    };
}

}
