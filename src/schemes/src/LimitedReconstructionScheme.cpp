#include "LimitedReconstructionScheme.hpp"
#include "EulerSchemeInternal.hpp"
namespace cfd {
void LimitedReconstructionScheme::evaluate(Step& step) const { detail::evaluateEuler(step, physics_, riemann_, 3, &passes_); }
}
