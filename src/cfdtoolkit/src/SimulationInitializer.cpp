#include "SimulationInitializer.hpp"
#include <vector>
namespace cfd {
SimulationState SimulationInitializer::create(const Initial& initial,const Mesh& mesh,const Physics& physics) const {
    SimulationState s(mesh.cells(),mesh.ghost(),false);
    for(int i=0;i<mesh.cells();++i){
        Conservative u=initial.cellAverage(mesh.face(i),mesh.face(i+1),physics);
        s.density[i]=u.density;s.momentum[i]=u.momentum;s.energy[i]=u.energy;
    }
    return s;
}
SimulationState SimulationInitializer::createLagrangian(const Initial& initial,const Mesh& mesh,const Physics& physics) const {
    SimulationState s(mesh.cells(),mesh.ghost(),true);
    std::vector<double> mean(static_cast<std::size_t>(mesh.cells()));
    for(int i=0;i<mesh.cells();++i){
        Primitive gas=physics.primitive(initial.cellAverage(mesh.face(i),mesh.face(i+1),physics));
        s.mass[i]=gas.density*mesh.dx(i);
        s.internalEnergy[i]=physics.internalEnergy(gas);
        mean[static_cast<std::size_t>(i)]=gas.velocity;
    }
    s.velocity[0]=mean.front();s.velocity[mesh.cells()]=mean.back();
    for(int i=1;i<mesh.cells();++i) s.velocity[i]=0.5*(mean[i-1]+mean[i]);
    return s;
}
}
