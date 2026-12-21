#include "HighOrderScheme.hpp"
#include "EulerCharacteristics.hpp"
#include "Boundary.hpp"
#include "PeriodicBoundary.hpp"
#include <array>
#include <vector>
#include <stdexcept>
#include <chrono>
#include <fstream>
#include <iomanip>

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

// (22.7): use one theta for both faces of a cell. In addition to
// the edge states, require positivity of the interior quadrature state
// (mean = left/6 + 2*middle/3 + right/6). This prevents a nearly vacuum
// cell average from being exhausted by fluxes from otherwise positive faces.
void limitCell(const Physics& physics, Conservative mean, Conservative left,
               Conservative right, Primitive& pLeft, Primitive& pRight) {
    for (int k=0;k<40;++k) {
        try {
            pLeft=physics.primitive(left);
            pRight=physics.primitive(right);
            const Conservative middle{(6*mean.density-left.density-right.density)/4,
                (6*mean.momentum-left.momentum-right.momentum)/4,
                (6*mean.energy-left.energy-right.energy)/4};
            physics.primitive(middle);
            return;
        } catch (const std::domain_error&) {
            left=blend(mean,left,0.5);
            right=blend(mean,right,0.5);
        }
    }
    pLeft=pRight=physics.primitive(mean);
}
}

HighOrderScheme::HighOrderScheme(const Physics& physics, const Riemann& riemann,
                                 ReconstructionMethod method, bool characteristic)
    : Scheme(physics,riemann), method_(method), characteristic_(characteristic) {}

// CHECK: RK3_SSP
void HighOrderScheme::evaluate(Step& step) const {
    using Clock = std::chrono::steady_clock;
    const auto now = [&] { return profiling_ ? Clock::now() : Clock::time_point{}; };
    const auto elapsed = [&](Clock::time_point start, double& total) {
        if (profiling_) total+=std::chrono::duration<double>(Clock::now()-start).count();
    };
    auto& state=step.state;
    const auto& mesh=step.mesh;
    const int n=mesh.cells(), g=mesh.ghost();
    if (g<3 || !step.boundary) throw std::invalid_argument("ENO/WENO require three ghost cells and boundary");
    const bool periodic=dynamic_cast<const PeriodicBoundary*>(step.boundary)!=nullptr;
    const int endFace=periodic ? n : n+1;
    std::vector<Conservative> initial(n), means(n+2*g), flux(n+1);
    std::vector<Primitive> primitive(n+2*g), leftFace(n+2), rightFace(n+2);
    std::vector<Conservative> leftEdge(n+2), rightEdge(n+2);
    for (int i=0;i<n;++i) initial[i]=get(state,i);
    // Each stage uses the same spatial operator and renews all ghost values.
    for (int stage=0;stage<3;++stage) {
        step.boundary->apply(state,mesh);
        for (int i=-g;i<n+g;++i) {
            means[i+g]=get(state,i);
            primitive[i+g]=physics_.primitive(means[i+g]);
        }
        for (int face=0;face<endFace;++face) {
            std::array<Conservative,6> stencil{};
            for (int k=0;k<6;++k) stencil[k]=means[face-3+k+g];
            Conservative left, right;
            if (characteristic_) {
                auto begin=now();
                const EulerCharacteristics basis(primitive[face-1+g],primitive[face+g],physics_.gamma());
                for (auto& q:stencil) q=basis.project(q);
                elapsed(begin,timings_.characteristics);
                begin=now();
                left=reconstruct(stencil,false,method_);
                right=reconstruct(stencil,true,method_);
                elapsed(begin,timings_.reconstruction);
                begin=now();
                left=basis.restore(left); right=basis.restore(right);
                elapsed(begin,timings_.characteristics);
            } else {
                const auto begin=now();
                left=reconstruct(stencil,false,method_);
                right=reconstruct(stencil,true,method_);
                elapsed(begin,timings_.reconstruction);
            }
            rightEdge[face]=left;
            leftEdge[face+1]=right;
        }
        if (periodic) {
            // The first and last grid face is the same physical face.
            rightEdge[n]=rightEdge[0];
        } else {
            leftEdge[0]=means[g-1];
            rightEdge[n+1]=means[n+g];
        }
        for (int i=periodic ? 1 : 0;i<(periodic ? n+1 : n+2);++i)
            limitCell(physics_,means[i-1+g],leftEdge[i],rightEdge[i],leftFace[i],rightFace[i]);
        if (periodic) rightFace[0]=rightFace[n];
        const auto fluxBegin=now();
        for (int face=0;face<endFace;++face)
            flux[face]=riemann_.interfaceFlux(rightFace[face],leftFace[face+1]);
        if (periodic) flux[n]=flux[0];
        elapsed(fluxBegin,timings_.flux);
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
void HighOrderScheme::writeDiagnostics(SimulationState& state, const Mesh& mesh,
                                       const Boundary& boundary, const std::string& path) const {
    // Diagnostic exactly as in §22.9: stencil/weights by density, not by characteristic components.
    boundary.apply(state,mesh);
    std::ofstream out(path);
    out << std::setprecision(16) << "x,S0,S1,S2\n";
    for (int i=0;i<mesh.cells();++i) {
        Stencil q{};
        for (int k=0;k<5;++k) q[k]=state.density[i+k-2];
        Weights w{};
        if (method_==ReconstructionMethod::ENO3) w[enoStencil(q)]=1;
        else w=wenoWeights(q);
        out << mesh.center(i) << ',' << w[0] << ',' << w[1] << ',' << w[2] << '\n';
    }
    if (!out) throw std::runtime_error("cannot write reconstruction diagnostics");
}

}
