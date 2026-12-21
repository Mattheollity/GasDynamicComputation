#include "MacCormackScheme.hpp"
#include "EulerSchemeInternal.hpp"
namespace cfd {
void MacCormackScheme::evaluate(Step& step) const { detail::evaluateEuler(step, physics_, riemann_, 5); }
}
