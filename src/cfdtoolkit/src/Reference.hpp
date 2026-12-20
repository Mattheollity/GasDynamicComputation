#pragma once
#include <Initial.hpp>
#include "ExactRiemann.hpp"
namespace cfd {
class Reference {
public:
    Reference(const Initial& initial, const Physics& physics, const ExactRiemann& riemann);
    Primitive at(double x, double time) const;
    double meanDensity(double left, double right, double time) const;
private:
    Primitive sample(double speed) const;
    double integrateSegment(double left, double right, double time) const;
    const Initial& initial_;
    const Physics& physics_;
    const ExactRiemann& riemann_;
    RiemannSolution solution_;
    bool smooth_;
};
}
