#include "Reconstruction.hpp"
#include <cmath>

namespace cfd {
namespace {
// Cell averages -> right face; mirror the data for the opposite face (21.3).
double candidate(const Stencil& q, int s) {
    switch (s) {
        case 0: return (2*q[0]-7*q[1]+11*q[2])/6;
        case 1: return (-q[1]+5*q[2]+2*q[3])/6;
        default: return (2*q[2]+5*q[3]-q[4])/6;
    }
}
double square(double x) { return x*x; }
}

// CHECK: ENO3_RECON
int enoStencil(const Stencil& q) {
    // (21.10 in the text: §21.10 algorithm) two sequential comparisons.
    const double d0 = q[0]-2*q[1]+q[2];
    const double d1 = q[1]-2*q[2]+q[3];
    const double d2 = q[2]-2*q[3]+q[4];
    if (std::abs(q[2]-q[1]) < std::abs(q[3]-q[2]))
        return std::abs(d0) < std::abs(d1) ? 0 : 1;
    return std::abs(d1) < std::abs(d2) ? 1 : 2;
}

// CHECK: WENO5_WEIGHTS
Weights wenoWeights(const Stencil& q) {
    // (22.5), (22.6): Jiang-Shu indicators and normalized nonlinear weights.
    const double b0 = (13.0/12)*square(q[0]-2*q[1]+q[2]) + 0.25*square(q[0]-4*q[1]+3*q[2]);
    const double b1 = (13.0/12)*square(q[1]-2*q[2]+q[3]) + 0.25*square(q[1]-q[3]);
    const double b2 = (13.0/12)*square(q[2]-2*q[3]+q[4]) + 0.25*square(3*q[2]-4*q[3]+q[4]);
    constexpr double eps = 1e-6;
    const double a0 = 0.1/square(eps+b0), a1 = 0.6/square(eps+b1), a2 = 0.3/square(eps+b2);
    const double sum = a0+a1+a2;
    return {a0/sum, a1/sum, a2/sum};
}

double reconstructFace(const Stencil& q, ReconstructionMethod method) {
    if (method == ReconstructionMethod::ENO3) return candidate(q, enoStencil(q));
    const auto w = wenoWeights(q);
    return w[0]*candidate(q,0)+w[1]*candidate(q,1)+w[2]*candidate(q,2);
}
}
