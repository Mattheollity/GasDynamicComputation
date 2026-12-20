#include "GodunovKolganScheme.hpp"
#include "EulerSchemeInternal.hpp"
namespace cfd {
void GodunovKolganScheme::evaluate(Step& step) const { detail::evaluateEuler(step, physics_, riemann_, 1); }
}
