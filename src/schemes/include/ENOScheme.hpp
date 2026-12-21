#pragma once
#include "HighOrderScheme.hpp"
namespace cfd {
class ENOScheme final : public HighOrderScheme {
public:
    ENOScheme(const Physics& p, const Riemann& r, bool characteristic = true)
        : HighOrderScheme(p,r,ReconstructionMethod::ENO3,characteristic) {}
};
}
