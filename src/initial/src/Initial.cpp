#include <Initial.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace cfd {
Initial::Initial(std::string name, Primitive left, Primitive right, double split)
    : name_(std::move(name)), left_(left), right_(right), split_(split) {
    if (name_ == "toro1") { left_ = {1.0, 0.0, 1.0}; right_ = {0.125, 0.0, 0.1}; }
    if (name_ == "toro2") { left_ = {1.0, -2.0, 0.4}; right_ = {1.0, 2.0, 0.4}; }
    if (name_ == "toro3") { left_ = {1.0, 0.0, 1000.0}; right_ = {1.0, 0.0, 0.01}; }
    if (name_ == "toro4") { left_ = {1.0, 0.0, 0.01}; right_ = {1.0, 0.0, 100.0}; }
    if (name_ == "toro5") { left_ = {5.99924, 19.5975, 460.894}; right_ = {5.99242, -6.19633, 46.0950}; }
    if (name_ == "lax") { left_ = {0.445, 0.698, 3.528}; right_ = {0.5, 0.0, 0.571}; }
    if (name_ == "smooth" || name_ == "uniform" || name_ == "riemann" || name_ == "toro1" || name_ == "toro2"
        || name_ == "toro3" || name_ == "toro4" || name_ == "toro5" || name_ == "lax") return;
    throw std::invalid_argument("unknown initial condition: " + name_);
}

Primitive Initial::at(double x) const {
    if (name_ == "smooth") return {1.0 + 0.2 * std::sin(2.0 * std::acos(-1.0) * x), 1.0, 1.0};
    if (name_ == "uniform") return left_;
    return x < split_ ? left_ : right_;
}

Conservative Initial::cellAverage(double leftEdge, double rightEdge, const Physics& physics) const {
    if (name_ == "smooth") {
        const double k = 2.0 * std::acos(-1.0);
        const double mean = 1.0 + 0.2 * (std::cos(k * leftEdge) - std::cos(k * rightEdge))
            / (k * (rightEdge - leftEdge));
        return physics.conserve({mean, 1.0, 1.0});
    }
    if (name_ == "uniform") return physics.conserve(left_);
    const double fraction = std::clamp((split_ - leftEdge) / (rightEdge - leftEdge), 0.0, 1.0);
    const Conservative a = physics.conserve(left_);
    const Conservative b = physics.conserve(right_);
    return {
        fraction * a.density + (1.0 - fraction) * b.density,
        fraction * a.momentum + (1.0 - fraction) * b.momentum,
        fraction * a.energy + (1.0 - fraction) * b.energy
    };
}

std::string Initial::name() const { return name_; }
double Initial::split() const { return split_; }
Primitive Initial::leftState() const { return left_; }
Primitive Initial::rightState() const { return right_; }
bool Initial::isRiemann() const { return name_ != "smooth" && name_ != "uniform"; }
}
