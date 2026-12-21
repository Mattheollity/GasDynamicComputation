#pragma once
#include "Riemann.hpp"

namespace cfd {
class ExactRiemann final : public Riemann {
public:
    explicit ExactRiemann(const Physics& physics);
    Conservative interfaceFlux(Primitive left, Primitive right) const override;
    RiemannSolution solve(Primitive left, Primitive right) const;
private:
    struct WaveFunction { double value; double derivative; };
    WaveFunction wave(double pressure, Primitive state) const;
    double guess(Primitive left, Primitive right) const;
    double pressureStar(Primitive left, Primitive right, double initialGuess, int& iterations) const;
    double starDensity(double pressure, Primitive state) const;
    const Physics& physics_;
};
}
