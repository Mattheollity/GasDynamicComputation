#include "GodunovScheme.hpp"
#include "EulerSchemeInternal.hpp"
namespace cfd {
void GodunovScheme::evaluate(Step& step) const { detail::evaluateEuler(step, physics_, riemann_, 0); }
}
