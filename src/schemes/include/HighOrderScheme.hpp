#pragma once
#include "Scheme.hpp"
#include "Reconstruction.hpp"

namespace cfd {
class HighOrderScheme : public Scheme {
public:
    HighOrderScheme(const Physics& physics, const Riemann& riemann,
                    ReconstructionMethod method, bool characteristic = true);
    void evaluate(Step& step) const override;
private:
    ReconstructionMethod method_;
    bool characteristic_;
};
}
