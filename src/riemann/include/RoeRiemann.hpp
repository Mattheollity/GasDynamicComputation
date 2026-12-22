#pragma once
#include "Riemann.hpp"
namespace cfd {
class RoeRiemann final : public Riemann {
public:
    RoeRiemann(const Physics& physics, bool entropyFix=true, bool positivityFix=true)
        : physics_(physics), entropyFix_(entropyFix), positivityFix_(positivityFix) {}
    Conservative interfaceFlux(Primitive left,Primitive right) const override;
    std::size_t fallbackCount() const { return fallbackCount_; }
private:
    const Physics& physics_;
    bool entropyFix_;
    bool positivityFix_;
    mutable std::size_t fallbackCount_ = 0;
};
}
