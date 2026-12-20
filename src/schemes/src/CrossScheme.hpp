#pragma once
#include <cfd/physics/Physics.hpp>
#include <string>

namespace cfd {
class CrossScheme {
public:
    CrossSpatial evaluate(const CrossState& state, const Physics& physics,
        double linearViscosity, double quadraticViscosity, const std::string& boundary) const;
private:
    static double nodalMass(const CrossState& state, std::size_t index);
};
}
