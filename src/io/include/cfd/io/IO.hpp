#pragma once
#include <cfd/physics/Physics.hpp>
#include <string>
#include <vector>
#include <cstddef>

namespace cfd {
struct RunConfig {
    std::string caseName = "toro1";
    std::string scheme = "godunov";
    std::string solver = "exact";
    std::string integrator = "euler";
    std::string boundary = "outflow";
    std::string output = "results";
    Primitive left{1.0, 0.0, 1.0};
    Primitive right{0.125, 0.0, 0.1};
    double gamma = 1.4;
    double cfl = 0.45;
    double viscosityLinear = 0.0;
    double viscosityQuadratic = 2.0;
    double xMin = 0.0;
    double xMax = 1.0;
    double split = 0.5;
    double endTime = 0.25;
    std::size_t cells = 200;
    int threads = 1;
    std::vector<double> outputTimes;
};

struct ResultRow {
    double x;
    Primitive computed;
    Primitive exact;
    double exactMeanDensity;
};

struct ResultMetrics {
    double time = 0.0;
    double l1Density = 0.0;
    double excessVariation = 0.0;
    double exactVariation = 0.0;
    double mass = 0.0;
    double momentum = 0.0;
    double energy = 0.0;
    double wallSeconds = 0.0;
    double computeSeconds = 0.0;
    std::size_t steps = 0;
    std::size_t fallbacks = 0;
};

class IO {
public:
    RunConfig load(const std::string& path) const;
    static RunConfig preset(const std::string& name);
    void effectiveConfiguration(const std::string& path, const RunConfig& config) const;
    void profile(const std::string& path, const std::vector<ResultRow>& rows,
        const Physics& physics) const;
    void nodes(const std::string& path, const CrossState& state) const;
    void metrics(const std::string& path, const RunConfig& config,
        const ResultMetrics& metrics) const;
private:
    static std::string formatNumber(double value);
};
}
