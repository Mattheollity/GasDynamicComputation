#pragma once
#include <cfd/physics/Physics.hpp>
#include <string>

namespace cfd {
struct RiemannSolution {
    Primitive left;
    Primitive right;
    double pressure = 0.0;
    double velocity = 0.0;
    double leftDensity = 0.0;
    double rightDensity = 0.0;
    double leftHead = 0.0;
    double leftTail = 0.0;
    double rightHead = 0.0;
    double rightTail = 0.0;
    double initialGuess = 0.0;
    int iterations = 0;
    bool leftShock = false;
    bool rightShock = false;
};
class Riemann {
public:
    Riemann(const Physics& physics, std::string method = "exact");
    Conservative interfaceFlux(Primitive left, Primitive right) const;
    RiemannSolution solve(Primitive left, Primitive right) const;
    Primitive sample(const RiemannSolution& solution, double speed) const;
private:
    struct WaveFunction { double value; double derivative; };
    WaveFunction wave(double pressure, Primitive state) const;
    double guess(Primitive left, Primitive right) const;
    double pressureStar(Primitive left, Primitive right, int& iterations) const;
    double starDensity(double pressure, Primitive state) const;
    Conservative hllFlux(Primitive left, Primitive right) const;
    Primitive sampleLeft(const RiemannSolution& solution, double speed) const;
    Primitive sampleRight(const RiemannSolution& solution, double speed) const;
    const Physics& physics_;
    std::string method_;
};
}
