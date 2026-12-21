#pragma once
#include "Step.hpp"
#include "ComputationTask.hpp"
#include "SolveParameters.hpp"
#include "Riemann.hpp"
#include <cstddef>
namespace cfd {
class Scheme {
public:
    Scheme(const Physics& physics, const Riemann& riemann);
    virtual ~Scheme() = default;
    virtual void evaluate(Step& step) const = 0;
    std::size_t solve(ComputationTask& task) const;
protected:
    virtual double stableDt(const Mesh& mesh, const SimulationState& state, double cfl) const;
    const Physics& physics_;
    const Riemann& riemann_;
};
}
