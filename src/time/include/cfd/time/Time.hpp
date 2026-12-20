#pragma once
#include <cfd/physics/Physics.hpp>
#include <cfd/mesh/Mesh.hpp>
#include <string>
#include <vector>

namespace cfd {
struct TimeStage {
    double baseWeight;
    double currentWeight;
    double derivativeWeight;
};
class Time {
public:
    explicit Time(std::string method);
    double stepSize(const SimulationState& state, const Mesh& mesh,
        const Physics& physics, double cfl, double remaining) const;
    double crossStepSize(const CrossState& state, const Physics& physics,
        double cfl, double remaining, double linearViscosity, double quadraticViscosity) const;
    CrossState crossPredict(const CrossState& state, const CrossSpatial& spatial,
        double dt, double gamma, bool fixedEnds) const;
    void crossCorrect(CrossState& state, const CrossSpatial& spatial,
        double dt, bool fixedEnds) const;
    std::vector<TimeStage> stages() const;
    SimulationState advance(const SimulationState& base, const SimulationState& current,
        const std::vector<Conservative>& derivative, const Mesh& mesh, double dt,
        TimeStage stage) const;
private:
    std::string method_;
};
}
