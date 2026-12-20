#include <cfd/riemann/Riemann.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace cfd {
Riemann::Riemann(const Physics& physics, std::string method)
    : physics_(physics), method_(std::move(method)) {
    if (method_ != "exact" && method_ != "hll") throw std::invalid_argument("unsupported Riemann solver");
}

Riemann::WaveFunction Riemann::wave(double pressure, Primitive state) const {
    const double gamma = physics_.gamma();
    const double sound = physics_.soundSpeed(state);
    const double ratio = pressure / state.pressure;
    if (pressure <= state.pressure) {
        const double power = (gamma - 1.0) / (2.0 * gamma);
        const double value = 2.0 * sound / (gamma - 1.0) * (std::pow(ratio, power) - 1.0);
        const double derivative = std::pow(ratio, -(gamma + 1.0) / (2.0 * gamma)) / (state.density * sound);
        return {value, derivative};
    }
    const double a = 2.0 / ((gamma + 1.0) * state.density);
    const double b = (gamma - 1.0) / (gamma + 1.0) * state.pressure;
    const double root = std::sqrt(a / (pressure + b));
    return {(pressure - state.pressure) * root,
        root * (1.0 - (pressure - state.pressure) / (2.0 * (pressure + b)))};
}

double Riemann::guess(Primitive left, Primitive right) const {
    const double gamma = physics_.gamma();
    const double aLeft = physics_.soundSpeed(left);
    const double aRight = physics_.soundSpeed(right);
    const double pMin = std::min(left.pressure, right.pressure);
    const double pMax = std::max(left.pressure, right.pressure);
    const double pv = std::max(1e-14,
        0.5 * (left.pressure + right.pressure) - 0.125 * (right.velocity - left.velocity)
        * (left.density + right.density) * (aLeft + aRight));
    if (pMax / pMin <= 2.0 && pv >= pMin && pv <= pMax) return pv;
    if (pv >= pMin) {
        const double gLeft = std::sqrt(2.0 / ((gamma + 1.0) * left.density)
            / (pv + (gamma - 1.0) / (gamma + 1.0) * left.pressure));
        const double gRight = std::sqrt(2.0 / ((gamma + 1.0) * right.density)
            / (pv + (gamma - 1.0) / (gamma + 1.0) * right.pressure));
        return std::max(1e-14, (gLeft * left.pressure + gRight * right.pressure
            - (right.velocity - left.velocity)) / (gLeft + gRight));
    }
    const double power = (gamma - 1.0) / (2.0 * gamma);
    const double numerator = aLeft + aRight - 0.5 * (gamma - 1.0) * (right.velocity - left.velocity);
    const double denominator = aLeft / std::pow(left.pressure, power)
        + aRight / std::pow(right.pressure, power);
    return std::max(1e-14, std::pow(numerator / denominator, 1.0 / power));
}

double Riemann::pressureStar(Primitive left, Primitive right, int& iterations) const {
    const double separation = right.velocity - left.velocity;
    const double limit = 2.0 * (physics_.soundSpeed(left) + physics_.soundSpeed(right))
        / (physics_.gamma() - 1.0);
    if (separation >= limit) throw std::domain_error("vacuum forms in Riemann problem");
    double pressure = guess(left, right);
    for (int index = 0; index < 100; ++index) {
        const WaveFunction l = wave(pressure, left);
        const WaveFunction r = wave(pressure, right);
        const double trial = pressure - (l.value + r.value + separation) / (l.derivative + r.derivative);
        const double next = trial > 0.0 && std::isfinite(trial) ? trial : pressure * 0.5;
        iterations = index + 1;
        if (2.0 * std::abs(next - pressure) / (next + pressure) < 1e-10) return next;
        pressure = next;
    }
    throw std::runtime_error("Riemann pressure iteration did not converge");
}

double Riemann::starDensity(double pressure, Primitive state) const {
    const double gamma = physics_.gamma();
    const double ratio = pressure / state.pressure;
    if (pressure <= state.pressure) return state.density * std::pow(ratio, 1.0 / gamma);
    const double alpha = (gamma - 1.0) / (gamma + 1.0);
    return state.density * (ratio + alpha) / (alpha * ratio + 1.0);
}

RiemannSolution Riemann::solve(Primitive left, Primitive right) const {
    physics_.soundSpeed(left);
    physics_.soundSpeed(right);
    RiemannSolution result;
    result.left = left;
    result.right = right;
    result.initialGuess = guess(left, right);
    result.pressure = pressureStar(left, right, result.iterations);
    result.velocity = 0.5 * (left.velocity + right.velocity
        + wave(result.pressure, right).value - wave(result.pressure, left).value);
    result.leftDensity = starDensity(result.pressure, left);
    result.rightDensity = starDensity(result.pressure, right);
    const double gamma = physics_.gamma();
    const double aLeft = physics_.soundSpeed(left);
    const double aRight = physics_.soundSpeed(right);
    result.leftShock = result.pressure > left.pressure;
    result.rightShock = result.pressure > right.pressure;
    result.leftHead = result.leftShock
        ? left.velocity - aLeft * std::sqrt((gamma + 1.0) / (2.0 * gamma)
            * result.pressure / left.pressure + (gamma - 1.0) / (2.0 * gamma))
        : left.velocity - aLeft;
    result.leftTail = result.leftShock ? result.leftHead
        : result.velocity - aLeft * std::pow(result.pressure / left.pressure, (gamma - 1.0) / (2.0 * gamma));
    result.rightHead = result.rightShock
        ? right.velocity + aRight * std::sqrt((gamma + 1.0) / (2.0 * gamma)
            * result.pressure / right.pressure + (gamma - 1.0) / (2.0 * gamma))
        : right.velocity + aRight;
    result.rightTail = result.rightShock ? result.rightHead
        : result.velocity + aRight * std::pow(result.pressure / right.pressure, (gamma - 1.0) / (2.0 * gamma));
    return result;
}

Primitive Riemann::sampleLeft(const RiemannSolution& s, double speed) const {
    if (speed <= s.leftHead) return s.left;
    if (s.leftShock || speed >= s.leftTail) return {s.leftDensity, s.velocity, s.pressure};
    const double gamma = physics_.gamma();
    const double a = physics_.soundSpeed(s.left);
    const double velocity = 2.0 / (gamma + 1.0)
        * (a + 0.5 * (gamma - 1.0) * s.left.velocity + speed);
    const double sound = 2.0 / (gamma + 1.0)
        * (a + 0.5 * (gamma - 1.0) * (s.left.velocity - speed));
    const double ratio = sound / a;
    return {s.left.density * std::pow(ratio, 2.0 / (gamma - 1.0)), velocity,
        s.left.pressure * std::pow(ratio, 2.0 * gamma / (gamma - 1.0))};
}

Primitive Riemann::sampleRight(const RiemannSolution& s, double speed) const {
    if (speed >= s.rightHead) return s.right;
    if (s.rightShock || speed <= s.rightTail) return {s.rightDensity, s.velocity, s.pressure};
    const double gamma = physics_.gamma();
    const double a = physics_.soundSpeed(s.right);
    const double velocity = 2.0 / (gamma + 1.0)
        * (-a + 0.5 * (gamma - 1.0) * s.right.velocity + speed);
    const double sound = 2.0 / (gamma + 1.0)
        * (a - 0.5 * (gamma - 1.0) * (s.right.velocity - speed));
    const double ratio = sound / a;
    return {s.right.density * std::pow(ratio, 2.0 / (gamma - 1.0)), velocity,
        s.right.pressure * std::pow(ratio, 2.0 * gamma / (gamma - 1.0))};
}

Primitive Riemann::sample(const RiemannSolution& solution, double speed) const {
    if (speed <= solution.velocity) return sampleLeft(solution, speed);
    return sampleRight(solution, speed);
}

Conservative Riemann::hllFlux(Primitive left, Primitive right) const {
    const double sLeft = std::min(left.velocity - physics_.soundSpeed(left),
        right.velocity - physics_.soundSpeed(right));
    const double sRight = std::max(left.velocity + physics_.soundSpeed(left),
        right.velocity + physics_.soundSpeed(right));
    const Conservative fLeft = physics_.flux(left);
    const Conservative fRight = physics_.flux(right);
    if (sLeft >= 0.0) return fLeft;
    if (sRight <= 0.0) return fRight;
    return (1.0 / (sRight - sLeft)) * (sRight * fLeft - sLeft * fRight
        + (sLeft * sRight) * (physics_.conserve(right) - physics_.conserve(left)));
}

Conservative Riemann::interfaceFlux(Primitive left, Primitive right) const {
    if (method_ == "hll") return hllFlux(left, right);
    const RiemannSolution solution = solve(left, right);
    return physics_.flux(sample(solution, 0.0));
}
}
