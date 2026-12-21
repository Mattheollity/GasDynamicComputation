#include "WENOScheme.hpp"
#include "EulerSchemeInternal.hpp"
namespace cfd {
void WENOScheme::evaluate(Step& step) const { detail::evaluateEuler(step, physics_, riemann_, 4); }
}
