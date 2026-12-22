#pragma once
#include "HighOrderScheme.hpp"
namespace cfd {
class WENOScheme final : public HighOrderScheme {
public:
    WENOScheme(const Physics& p, const Riemann& r, bool characteristic = true)
        : HighOrderScheme(p,r,ReconstructionMethod::WENO5,characteristic) {}
};
}
