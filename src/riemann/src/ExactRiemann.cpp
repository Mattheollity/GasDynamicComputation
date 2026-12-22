#include "ExactRiemann.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace cfd {
ExactRiemann::ExactRiemann(const Physics& physics) : physics_(physics) {}
ExactRiemann::WaveFunction ExactRiemann::wave(double pressure, Primitive state) const {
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

double ExactRiemann::guess(Primitive left, Primitive right) const {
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

// CHECK: RIEMANN_EXACT
double ExactRiemann::pressureStar(Primitive left, Primitive right, double initialGuess, int& iterations) const {
    const double separation = right.velocity - left.velocity;
    const double limit = 2.0 * (physics_.soundSpeed(left) + physics_.soundSpeed(right))
        / (physics_.gamma() - 1.0);
    if (separation >= limit) throw std::domain_error("vacuum forms in Riemann problem");
    double pressure = initialGuess;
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

double ExactRiemann::starDensity(double pressure, Primitive state) const {
    const double gamma = physics_.gamma();
    const double ratio = pressure / state.pressure;
    if (pressure <= state.pressure) return state.density * std::pow(ratio, 1.0 / gamma);
    const double alpha = (gamma - 1.0) / (gamma + 1.0);
    return state.density * (ratio + alpha) / (alpha * ratio + 1.0);
}

RiemannSolution ExactRiemann::solve(Primitive left, Primitive right) const {
    physics_.soundSpeed(left);
    physics_.soundSpeed(right);
    RiemannSolution result;
    result.initial.first = left;
    result.initial.second = right;
    result.initialGuess = guess(left, right);
    result.pressure = pressureStar(left, right, result.initialGuess, result.iterations);
    result.velocity = 0.5 * (left.velocity + right.velocity
        + wave(result.pressure, right).value - wave(result.pressure, left).value);
    result.density.first = starDensity(result.pressure, left);
    result.density.second = starDensity(result.pressure, right);
    const double gamma = physics_.gamma();
    const double aLeft = physics_.soundSpeed(left);
    const double aRight = physics_.soundSpeed(right);
    result.shock.first = result.pressure > left.pressure;
    result.shock.second = result.pressure > right.pressure;
    result.head.first = result.shock.first
        ? left.velocity - aLeft * std::sqrt((gamma + 1.0) / (2.0 * gamma)
            * result.pressure / left.pressure + (gamma - 1.0) / (2.0 * gamma))
        : left.velocity - aLeft;
    result.tail.first = result.shock.first ? result.head.first
        : result.velocity - aLeft * std::pow(result.pressure / left.pressure, (gamma - 1.0) / (2.0 * gamma));
    result.head.second = result.shock.second
        ? right.velocity + aRight * std::sqrt((gamma + 1.0) / (2.0 * gamma)
            * result.pressure / right.pressure + (gamma - 1.0) / (2.0 * gamma))
        : right.velocity + aRight;
    result.tail.second = result.shock.second ? result.head.second
        : result.velocity + aRight * std::pow(result.pressure / right.pressure, (gamma - 1.0) / (2.0 * gamma));
    return result;
}


Conservative ExactRiemann::interfaceFlux(Primitive left, Primitive right) const {
    const RiemannSolution s = solve(left, right);
    Primitive atInterface;
    if (s.velocity >= 0.0) {
        if (0.0 <= s.head.first) atInterface = left;
        else if (s.shock.first || 0.0 >= s.tail.first)
            atInterface = {s.density.first, s.velocity, s.pressure};
        else {
            const double gamma = physics_.gamma();
            const double a = physics_.soundSpeed(left);
            const double velocity = 2.0 / (gamma + 1.0) * (a + 0.5 * (gamma - 1.0) * left.velocity);
            const double sound = 2.0 / (gamma + 1.0) * (a + 0.5 * (gamma - 1.0) * left.velocity);
            const double ratio = sound / a;
            atInterface = {left.density * std::pow(ratio, 2.0 / (gamma - 1.0)), velocity,
                left.pressure * std::pow(ratio, 2.0 * gamma / (gamma - 1.0))};
        }
    } else {
        if (0.0 >= s.head.second) atInterface = right;
        else if (s.shock.second || 0.0 <= s.tail.second)
            atInterface = {s.density.second, s.velocity, s.pressure};
        else {
            const double gamma = physics_.gamma();
            const double a = physics_.soundSpeed(right);
            const double velocity = 2.0 / (gamma + 1.0) * (-a + 0.5 * (gamma - 1.0) * right.velocity);
            const double sound = 2.0 / (gamma + 1.0) * (a - 0.5 * (gamma - 1.0) * right.velocity);
            const double ratio = sound / a;
            atInterface = {right.density * std::pow(ratio, 2.0 / (gamma - 1.0)), velocity,
                right.pressure * std::pow(ratio, 2.0 * gamma / (gamma - 1.0))};
        }
    }
    return physics_.flux(atInterface);
}
}
