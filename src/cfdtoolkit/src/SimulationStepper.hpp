#pragma once
#include <cfd/boundary/Boundary.hpp>
#include <cfd/parallel/Parallel.hpp>
#include <cfd/schemes/Schemes.hpp>
#include <cfd/time/Time.hpp>
namespace cfd {
class SimulationStepper {
public:
    SimulationStepper(const Mesh& mesh, const Physics& physics, const Riemann& riemann,
        Schemes& schemes, const Time& time, const Boundary& boundary, const Parallel& parallel);
    void step(SimulationState& state, double cfl, double remaining) const;
    void stepCross(CrossState& state, double cfl, double remaining,
        double linearViscosity, double quadraticViscosity, const std::string& boundary) const;
private:
    void prepare(SimulationState& state) const;
    void verify(const SimulationState& state) const;
    const Mesh& mesh_;
    const Physics& physics_;
    const Riemann& riemann_;
    Schemes& schemes_;
    const Time& time_;
    const Boundary& boundary_;
    const Parallel& parallel_;
};
}
