#pragma once
#include "Physics.hpp"
#include <utility>

namespace cfd {
struct RiemannSolution {
    std::pair<Primitive, Primitive> initial;
    double pressure = 0.0;
    double velocity = 0.0;
    std::pair<double, double> density{0.0, 0.0};
    std::pair<double, double> head{0.0, 0.0};
    std::pair<double, double> tail{0.0, 0.0};
    double initialGuess = 0.0;
    int iterations = 0;
    std::pair<bool, bool> shock{false, false};
};
class Riemann {
public:
    virtual ~Riemann() = default;
    virtual Conservative interfaceFlux(Primitive left, Primitive right) const = 0;
};
}
