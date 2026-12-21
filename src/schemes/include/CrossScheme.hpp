#pragma once
#include "Scheme.hpp"
namespace cfd {
class CrossScheme final : public Scheme {
public:
    CrossScheme(const Physics& physics, const Riemann& riemann,
        double linearViscosity = 0.0, double quadraticViscosity = 2.0,
        bool fixedEnds = false, bool periodic = false);
    void evaluate(Step& step) const override;
protected:
    double stableDt(const Mesh& mesh, const SimulationState& state, double cfl) const override;
private:
    double linear_, quadratic_;
    bool fixedEnds_, periodic_;
};
}
