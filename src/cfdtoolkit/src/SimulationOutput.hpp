#pragma once
#include "Reference.hpp"
#include "IO.hpp"
#include "Mesh.hpp"
namespace cfd {
class SimulationOutput {
public:
    SimulationOutput(const Mesh& mesh,const Physics& physics,const IO& io,const Reference& reference);
    ResultMetrics metrics(const SimulationState& state) const;
    void save(const std::string& path,const SimulationState& state) const;
    ResultMetrics metricsLagrangian(const Mesh& mesh,const SimulationState& state) const;
    void saveLagrangian(const std::string& path,const Mesh& mesh,const SimulationState& state) const;
    void saveLagrangianNodes(const std::string& path,const Mesh& mesh,const SimulationState& state) const;
private:
    std::vector<ResultRow> rows(const SimulationState& state) const;
    std::vector<ResultRow> rowsLagrangian(const Mesh& mesh,const SimulationState& state) const;
    const Mesh& mesh_;
    const Physics& physics_;
    const IO& io_;
    const Reference& reference_;
};
}
