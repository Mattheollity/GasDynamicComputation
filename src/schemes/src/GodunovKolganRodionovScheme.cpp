#include "GodunovKolganRodionovScheme.hpp"
#include "EulerSchemeInternal.hpp"
namespace cfd {
void GodunovKolganRodionovScheme::evaluate(Step& step) const { detail::evaluateEuler(step, physics_, riemann_, 2); }
}
