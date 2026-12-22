#pragma once
#include "Scheme.hpp"
namespace cfd {
namespace detail {
void evaluateEuler(Step& step, const Physics& physics, const Riemann& riemann, int method, std::size_t* passes=nullptr);
}
}
