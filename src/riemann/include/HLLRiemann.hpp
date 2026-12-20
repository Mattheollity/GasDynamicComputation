#pragma once
#include "Riemann.hpp"

namespace cfd {
class HLLRiemann final : public Riemann {
public:
    explicit HLLRiemann(const Physics& physics);
    Conservative interfaceFlux(Primitive left, Primitive right) const override;
private:
    const Physics& physics_;
};
}
