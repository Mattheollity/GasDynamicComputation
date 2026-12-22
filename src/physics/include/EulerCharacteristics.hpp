#pragma once
#include "Physics.hpp"

namespace cfd {
// Roe averages (17.8) define the characteristic basis at a face.
struct EulerCharacteristics {
    double velocity;
    double enthalpy;
    double sound;
    EulerCharacteristics(Primitive left, Primitive right, double gamma);
    Conservative project(Conservative q) const;
    Conservative restore(Conservative w) const;
};
}
