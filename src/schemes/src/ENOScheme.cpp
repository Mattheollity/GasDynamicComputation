#include "ENOScheme.hpp"
#include "EulerSchemeInternal.hpp"
namespace cfd {
void ENOScheme::evaluate(Step& step) const { detail::evaluateEuler(step, physics_, riemann_, 3); }
}
