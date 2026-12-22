#include "HighOrderScheme.hpp"
#include "EulerCharacteristics.hpp"
#include "Boundary.hpp"
#include "PeriodicBoundary.hpp"
#include <array>
#include <cmath>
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

// Lecture (22.7): scale both face deviations by the same coefficient.
// The midpoint is the remaining state in the Simpson decomposition
// mean = (left + 4*middle + right)/6. Keeping it admissible as well
// prevents a positive face reconstruction from concealing invalid averages.
bool admissible(const Conservative& q) {
    return std::isfinite(q.density) && std::isfinite(q.momentum) &&
           std::isfinite(q.energy) && q.density > 0 &&
           q.energy - 0.5*q.momentum*q.momentum/q.density > 0;
}

void limitCell(const Conservative& mean, Conservative& left, Conservative& right) {
    const Conservative middle{
        (6*mean.density-left.density-right.density)/4,
        (6*mean.momentum-left.momentum-right.momentum)/4,
        (6*mean.energy-left.energy-right.energy)/4
    };
    double theta = 1;
    while (!admissible(blend(mean,left,theta)) ||
           !admissible(blend(mean,right,theta)) ||
           !admissible(blend(mean,middle,theta))) {
        theta *= 0.5;
        if (theta < 1e-14) {
            left = right = mean;
            return;
        }
    }
    if (theta != 1) {
        left = blend(mean,left,theta);
        right = blend(mean,right,theta);
    }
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
    std::vector<Primitive> primitive(n+2*g);
    std::vector<Conservative> leftFace(n+2*g), rightFace(n+2*g);
    const auto cell = [n,g,periodic](int i) {
        return (periodic ? (i+n)%n : i)+g;
    };
    for (int i=0;i<n;++i) initial[i]=get(state,i);
    // Each stage uses the same spatial operator and renews all ghost values.
    for (int stage=0;stage<3;++stage) {
        step.boundary->apply(state,mesh);
        for (int i=-g;i<n+g;++i) {
            means[i+g]=get(state,i);
            primitive[i+g]=physics_.primitive(means[i+g]);
        }
        leftFace = means;
        rightFace = means;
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
            rightFace[cell(face-1)] = left;
            leftFace[cell(face)] = right;
        }
        // Limit once per cell, before any Riemann solve; periodic faces share
        // the same pair of states. Cell averages are never overwritten.
        const auto limitBegin=now();
        for (int i=periodic ? 0 : -1; i<(periodic ? n : n+1); ++i) {
            const int j = cell(i);
            limitCell(means[j],leftFace[j],rightFace[j]);
        }
        elapsed(limitBegin,timings_.reconstruction);
        for (int face=0;face<endFace;++face) {
            const auto fluxBegin=now();
            flux[face]=riemann_.interfaceFlux(
                physics_.primitive(rightFace[cell(face-1)]),
                physics_.primitive(leftFace[cell(face)]));
            elapsed(fluxBegin,timings_.flux);
        }
        if (periodic) flux[n]=flux[0];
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
