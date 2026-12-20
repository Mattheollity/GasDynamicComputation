#include "SimulationOutput.hpp"
#include <cmath>
namespace cfd {
SimulationOutput::SimulationOutput(const Mesh& mesh, const Physics& physics,
    const IO& io, const Reference& reference)
    : mesh_(mesh), physics_(physics), io_(io), reference_(reference) {}

std::vector<ResultRow> SimulationOutput::rows(const SimulationState& state) const {
    std::vector<ResultRow> result;
    result.reserve(mesh_.cells());
    for (std::size_t index = mesh_.first(); index < mesh_.end(); ++index) {
        const double x = mesh_.center(static_cast<int>(index - mesh_.first()));
        result.push_back({x, physics_.primitive(state.get(index)), reference_.at(x, state.time),
            reference_.meanDensity(mesh_.face(static_cast<int>(index - mesh_.first())), mesh_.face(static_cast<int>(index - mesh_.first() + 1)), state.time)});
    }
    return result;
}

ResultMetrics SimulationOutput::metrics(const SimulationState& state) const {
    const auto data = rows(state);
    ResultMetrics result;
    result.time = state.time;
    for (std::size_t index = 0; index < data.size(); ++index) {
        result.l1Density += mesh_.dx() * std::abs(data[index].computed.density - data[index].exactMeanDensity);
        const Conservative conserved = state.get(index + mesh_.first());
        result.mass += conserved.density * mesh_.dx();
        result.momentum += conserved.momentum * mesh_.dx();
        result.energy += conserved.energy * mesh_.dx();
    }
    for (std::size_t index = 1; index < data.size(); ++index) {
        result.excessVariation += std::abs(data[index].computed.density - data[index - 1].computed.density);
        result.exactVariation += std::abs(data[index].exactMeanDensity - data[index - 1].exactMeanDensity);
    }
    result.excessVariation -= result.exactVariation;
    return result;
}
void SimulationOutput::save(const std::string& path, const SimulationState& state) const {
    io_.profile(path, rows(state), physics_);
}
}

namespace cfd {
std::vector<ResultRow> SimulationOutput::rowsLagrangian(const Mesh& mesh,const SimulationState& state) const {
    std::vector<ResultRow> result;
    for(int i=0;i<mesh.cells();++i) {
        double left=mesh.face(i),right=mesh.face(i+1),width=right-left;
        double density=state.mass[i]/width;
        double velocity=0.5*(state.velocity[i]+state.velocity[i+1]);
        double pressure=(physics_.gamma()-1)*density*state.internalEnergy[i];
        double center=0.5*(left+right);
        result.push_back({center,{density,velocity,pressure},reference_.at(center,state.time),
            reference_.meanDensity(left,right,state.time)});
    }
    return result;
}
void SimulationOutput::saveLagrangian(const std::string& path,const Mesh& mesh,const SimulationState& state) const {
    io_.profile(path,rowsLagrangian(mesh,state),physics_);
}
void SimulationOutput::saveLagrangianNodes(const std::string& path,const Mesh& mesh,const SimulationState& state) const {
    io_.nodes(path,mesh,state);
}
ResultMetrics SimulationOutput::metricsLagrangian(const Mesh& mesh,const SimulationState& state) const {
    ResultMetrics result;
    auto data=rowsLagrangian(mesh,state);
    result.time=state.time;
    for(int i=0;i<mesh.cells();++i) {
        result.mass+=state.mass[i];
        result.energy+=state.mass[i]*state.internalEnergy[i];
        result.l1Density+=mesh.dx(i)*std::abs(data[i].computed.density-data[i].exactMeanDensity);
    }
    for(int i=0;i<=mesh.cells();++i) {
        double mass=0;
        if(i>0) mass+=0.5*state.mass[i-1];
        if(i<mesh.cells()) mass+=0.5*state.mass[i];
        result.momentum+=mass*state.velocity[i];
        result.energy+=0.5*mass*state.velocity[i]*state.velocity[i];
    }
    for(std::size_t i=1;i<data.size();++i) {
        result.excessVariation+=std::abs(data[i].computed.density-data[i-1].computed.density);
        result.exactVariation+=std::abs(data[i].exactMeanDensity-data[i-1].exactMeanDensity);
    }
    result.excessVariation-=result.exactVariation;
    return result;
}
}
