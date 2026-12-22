#include "GodunovScheme.hpp"
#include "EulerSchemeInternal.hpp"
namespace cfd {
// CHECK: GODUNOV_STEP
void GodunovScheme::evaluate(Step& step) const { detail::evaluateEuler(step, physics_, riemann_, 0); }
}
