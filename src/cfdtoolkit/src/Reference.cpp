#include "Reference.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace cfd {
static Primitive sampleLeft(const RiemannSolution& s, double speed, const Physics& physics) {
    if (speed <= s.head.first) return s.initial.first;
    if (s.shock.first || speed >= s.tail.first) return {s.density.first, s.velocity, s.pressure};
    const double gamma = physics.gamma();
    const double a = physics.soundSpeed(s.initial.first);
    const double velocity = 2.0 / (gamma + 1.0)
        * (a + 0.5 * (gamma - 1.0) * s.initial.first.velocity + speed);
    const double sound = 2.0 / (gamma + 1.0)
        * (a + 0.5 * (gamma - 1.0) * (s.initial.first.velocity - speed));
    const double ratio = sound / a;
    return {s.initial.first.density * std::pow(ratio, 2.0 / (gamma - 1.0)), velocity,
        s.initial.first.pressure * std::pow(ratio, 2.0 * gamma / (gamma - 1.0))};
}

static Primitive sampleRight(const RiemannSolution& s, double speed, const Physics& physics) {
    if (speed >= s.head.second) return s.initial.second;
    if (s.shock.second || speed <= s.tail.second) return {s.density.second, s.velocity, s.pressure};
    const double gamma = physics.gamma();
    const double a = physics.soundSpeed(s.initial.second);
    const double velocity = 2.0 / (gamma + 1.0)
        * (-a + 0.5 * (gamma - 1.0) * s.initial.second.velocity + speed);
    const double sound = 2.0 / (gamma + 1.0)
        * (a - 0.5 * (gamma - 1.0) * (s.initial.second.velocity - speed));
    const double ratio = sound / a;
    return {s.initial.second.density * std::pow(ratio, 2.0 / (gamma - 1.0)), velocity,
        s.initial.second.pressure * std::pow(ratio, 2.0 * gamma / (gamma - 1.0))};
}

Primitive Reference::sample(double speed) const {
    if (speed <= solution_.velocity) return sampleLeft(solution_, speed, physics_);
    return sampleRight(solution_, speed, physics_);
}

Reference::Reference(const Initial& initial, const Physics& physics, const ExactRiemann& riemann)
    : initial_(initial), physics_(physics), riemann_(riemann), smooth_(!initial.isRiemann()) {
    if (!smooth_) solution_ = riemann_.solve(initial_.leftState(), initial_.rightState());
}
Primitive Reference::at(double x, double time) const {
    if (smooth_) return initial_.name() == "smooth" ? initial_.at(x - time) : initial_.at(x);
    if (time <= 0.0) return initial_.at(x);
    return sample((x - initial_.split()) / time);
}

double Reference::integrateSegment(double left, double right, double time) const {
    const std::array<double, 8> nodes{
        0.09501250983763744, 0.2816035507792589, 0.4580167776572274,
        0.6178762444026437, 0.755404408355003, 0.8656312023878318,
        0.9445750230732326, 0.9894009349916499};
    const std::array<double, 8> weights{
        0.1894506104550685, 0.1826034150449236, 0.1691565193950025,
        0.1495959888165767, 0.1246289712555339, 0.0951585116824928,
        0.0622535239386479, 0.0271524594117541};
    const double midpoint = 0.5 * (left + right);
    const double radius = 0.5 * (right - left);
    double sum = 0.0;
    for (std::size_t index = 0; index < nodes.size(); ++index)
        sum += weights[index] * (at(midpoint - radius * nodes[index], time).density
            + at(midpoint + radius * nodes[index], time).density);
    return radius * sum;
}

double Reference::meanDensity(double left, double right, double time) const {
    if (initial_.name() == "uniform") return initial_.at(left).density;
    if (smooth_) {
        const double k = 2.0 * std::acos(-1.0);
        return 1.0 + 0.2 * (std::cos(k * (left - time)) - std::cos(k * (right - time)))
            / (k * (right - left));
    }
    std::vector<double> cuts{left, right};
    const double origin = initial_.split();
    const std::array<double, 5> speeds{solution_.head.first, solution_.tail.first,
        solution_.velocity, solution_.tail.second, solution_.head.second};
    for (const double speed : speeds) {
        const double location = origin + speed * time;
        if (location > left && location < right) cuts.push_back(location);
    }
    std::sort(cuts.begin(), cuts.end());
    double sum = 0.0;
    for (std::size_t index = 1; index < cuts.size(); ++index)
        sum += integrateSegment(cuts[index - 1], cuts[index], time);
    return sum / (right - left);
}
}
