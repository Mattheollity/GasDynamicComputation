#pragma once
#include <Physics.hpp>
#include <Mesh.hpp>
#include <string>
#include <vector>
#include <cstddef>

namespace cfd {
struct RunConfig {
    std::string caseName = "toro1";
    std::string scheme = "godunov";
    std::string solver = "exact";
    std::string boundary = "outflow";
    std::string output = "results";
    std::string taskDirectory;
    std::string examInput;
    std::string rightBoundary;
    bool characteristic = true;
    bool spatial5TimeStep = false;
    bool profileParts = false;
    double maccormackKappa = 1;
    bool maccormackAlternate = false;
    std::string resumeDirectory;
    std::size_t resumeStep = 0;
    std::size_t checkpointEvery = 1;
    Primitive left{1.0, 0.0, 1.0};
    Primitive right{0.125, 0.0, 0.1};
    double gamma = 1.4;
    double cfl = 0.45;
    double startupCfl = 0.0;
    std::size_t startupSteps = 0;
    std::string crossEnergy = "legacy";
    double viscosityLinear = 0.0;
    double viscosityQuadratic = 2.0;
    double xMin = 0.0;
    double xMax = 1.0;
    double split = 0.5;
    double startTime = 0.0;
    double endTime = 0.25;
    double minDt = 0.0;
    double maxDt = 1.0;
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
    std::string outputDirectory;
};

class IO {
public:
    RunConfig load(const std::string& path) const;
    RunConfig loadExam(const std::string& path) const;
    RunConfig loadTask(const std::string& directory) const;
    static RunConfig preset(const std::string& name);
    void effectiveConfiguration(const std::string& path, const RunConfig& config) const;
    void profile(const std::string& path, const std::vector<ResultRow>& rows,
        const Physics& physics) const;
    void nodes(const std::string& path, const Mesh& mesh, const SimulationState& state) const;
    void metrics(const std::string& path, const RunConfig& config,
        const ResultMetrics& metrics) const;
private:
    static std::string formatNumber(double value);
};
}
