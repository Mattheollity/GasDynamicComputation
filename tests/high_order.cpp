#include "HLLCRiemann.hpp"
#include "EulerCharacteristics.hpp"
#include "Reconstruction.hpp"
#include <cmath>

int main() {
    cfd::Physics physics(1.4);
    cfd::HLLCRiemann hllc(physics);
    // §20.5, initial Sod flux; §20.7 stationary contact.
    const auto sod=hllc.interfaceFlux({1,0,1},{0.125,0,0.1});
    if (std::abs(sod.density-.4311)>1e-4 || std::abs(sod.momentum-.4900)>1e-4 ||
        std::abs(sod.energy-1.1629)>1e-4) return 1;
    const auto contact=hllc.interfaceFlux({1.4,0,1},{1,0,1});
    if (std::abs(contact.density)>1e-12 || std::abs(contact.momentum-1)>1e-12 ||
        std::abs(contact.energy)>1e-12) return 2;
    const cfd::EulerCharacteristics basis({1,0.7,1},{0.4,-0.2,0.5},1.4);
    const auto q=physics.conserve({1.3,-0.2,0.7}), back=basis.restore(basis.project(q));
    if (std::abs(q.density-back.density)>1e-12 || std::abs(q.momentum-back.momentum)>1e-12 ||
        std::abs(q.energy-back.energy)>1e-12) return 3;
    const cfd::Stencil example{1,1.2,1.3,1.35,.1};
    if (cfd::enoStencil(example)!=1 ||
        std::abs(cfd::reconstructFace(example,cfd::ReconstructionMethod::ENO3)-4.0/3)>1e-12 ||
        std::abs(cfd::reconstructFace(example,cfd::ReconstructionMethod::WENO5)-1.332)>0.001) return 4;
    return 0;
}
