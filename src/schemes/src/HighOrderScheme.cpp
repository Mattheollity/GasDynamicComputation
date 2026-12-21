#include "HighOrderScheme.hpp"
#include "EulerCharacteristics.hpp"
#include "Boundary.hpp"
#include <array>
#include <vector>
#include <stdexcept>

namespace cfd {
namespace {
Conservative get(const SimulationState& s, int i) {
    return {s.density[i],s.momentum[i],s.energy[i]};
}
void put(SimulationState& s, int i, Conservative q) {
    s.density[i]=q.density; s.momentum[i]=q.momentum; s.energy[i]=q.energy;
}
Conservative blend(Conservative a, Conservative b, double t) {
    return {a.density+t*(b.density-a.density),
            a.momentum+t*(b.momentum-a.momentum),
            a.energy+t*(b.energy-a.energy)};
}
Conservative reconstruct(const std::array<Conservative,6>& stencil, bool right,
                         ReconstructionMethod method) {
    Stencil density{}, momentum{}, energy{};
    for (int k=0;k<5;++k) {
        const auto q = stencil[right ? 5-k : k];
        density[k]=q.density; momentum[k]=q.momentum; energy[k]=q.energy;
    }
    return {reconstructFace(density,method),reconstructFace(momentum,method),
            reconstructFace(energy,method)};
}

// CHECK: POSITIVITY
Primitive faceState(const Physics& physics, Conservative edge, Conservative mean) {
    // (22.7): shrink the deviation from the cell average only if needed.
    for (int k=0;k<40;++k) {
        try { return physics.primitive(edge); }
        catch (const std::domain_error&) { edge=blend(mean,edge,0.5); }
    }
    return physics.primitive(mean);
}
}

HighOrderScheme::HighOrderScheme(const Physics& physics, const Riemann& riemann,
                                 ReconstructionMethod method, bool characteristic)
    : Scheme(physics,riemann), method_(method), characteristic_(characteristic) {}

// CHECK: RK3_SSP
void HighOrderScheme::evaluate(Step& step) const {
    auto& state=step.state;
    const auto& mesh=step.mesh;
    const int n=mesh.cells(), g=mesh.ghost();
    if (g<3 || !step.boundary) throw std::invalid_argument("ENO/WENO require three ghost cells and boundary");
    std::vector<Conservative> initial(n), means(n+2*g), flux(n+1);
    std::vector<Primitive> primitive(n+2*g);
    for (int i=0;i<n;++i) initial[i]=get(state,i);
    // Each stage uses the same spatial operator and renews all ghost values.
    for (int stage=0;stage<3;++stage) {
        step.boundary->apply(state,mesh);
        for (int i=-g;i<n+g;++i) {
            means[i+g]=get(state,i);
            primitive[i+g]=physics_.primitive(means[i+g]);
        }
        for (int face=0;face<=n;++face) {
            std::array<Conservative,6> stencil{};
            for (int k=0;k<6;++k) stencil[k]=means[face-3+k+g];
            Conservative left, right;
            if (characteristic_) {
                const EulerCharacteristics basis(primitive[face-1+g],primitive[face+g],physics_.gamma());
                for (auto& q:stencil) q=basis.project(q);
                left=basis.restore(reconstruct(stencil,false,method_));
                right=basis.restore(reconstruct(stencil,true,method_));
            } else {
                left=reconstruct(stencil,false,method_);
                right=reconstruct(stencil,true,method_);
            }
            flux[face]=riemann_.interfaceFlux(faceState(physics_,left,means[face-1+g]),
                                            faceState(physics_,right,means[face+g]));
        }
        for (int i=0;i<n;++i) {
            const double r=step.dt/mesh.dx(i);
            const auto q=means[i+g];
            const Conservative euler{q.density-r*(flux[i+1].density-flux[i].density),
                q.momentum-r*(flux[i+1].momentum-flux[i].momentum),
                q.energy-r*(flux[i+1].energy-flux[i].energy)};
            const auto next=stage==0 ? euler : blend(initial[i],euler,stage==1 ? 0.25 : 2.0/3);
            // Intermediate stages are checked when the next spatial operator converts them.
            if (stage==2) physics_.primitive(next);
            put(state,i,next);
        }
    }
}
}
