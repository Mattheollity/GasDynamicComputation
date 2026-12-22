#pragma once
#include <vector>
#include <cstddef>
namespace cfd {
class Mesh;
struct SimulationState;
class Output;
enum class ParallelMode { Serial, OpenMP };
struct SolveParameters {
    double startTime = 0.0;
    double endTime = 0.25;
    double minDt = 0.0;
    double maxDt = 1.0;
    double cfl = 0.45;
    double startupCfl = 0.0;
    std::size_t startupSteps = 0;
    int threads = 1;
    bool retryRejectedSteps = true;
    std::size_t stepOffset = 0;
    ParallelMode parallelMode = ParallelMode::Serial;
    Output* output = nullptr;
    std::vector<double> outputTimes;
};
class Output {
public:
    virtual ~Output() = default;
    virtual void write(const Mesh& mesh, const SimulationState& state) = 0;
    virtual void checkpoint(const Mesh&, const SimulationState&, std::size_t) {}
};
}
