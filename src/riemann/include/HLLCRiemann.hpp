#pragma once
#include "Riemann.hpp"

namespace cfd {
class HLLCRiemann final : public Riemann {
public:
    explicit HLLCRiemann(const Physics& physics) : physics_(physics) {}
    Conservative interfaceFlux(Primitive left, Primitive right) const override;
private:
    const Physics& physics_;
};
}
