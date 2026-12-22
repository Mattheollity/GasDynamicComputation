#pragma once
#include <array>

namespace cfd {
using Stencil = std::array<double, 5>;
using Weights = std::array<double, 3>;
enum class ReconstructionMethod { ENO3, WENO5 };

int enoStencil(const Stencil& q);
Weights wenoWeights(const Stencil& q);
double reconstructFace(const Stencil& q, ReconstructionMethod method);
}
