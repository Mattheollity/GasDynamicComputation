#pragma once
#include "Scheme.hpp"
namespace cfd {
class MacCormackScheme final : public Scheme {
public:
    MacCormackScheme(const Physics& physics, const Riemann& riemann,
                     double kappa = 1, bool alternate = false)
        : Scheme(physics,riemann), kappa_(kappa), alternate_(alternate) {}
    void evaluate(Step& step) const override;
private:
    double kappa_;
    bool alternate_;
};
}
