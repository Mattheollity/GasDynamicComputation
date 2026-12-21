#pragma once
#include "Riemann.hpp"
namespace cfd {
class RoeRiemann final : public Riemann {
public:
    RoeRiemann(const Physics& physics,bool entropyFix=true):physics_(physics),entropyFix_(entropyFix){}
    Conservative interfaceFlux(Primitive left,Primitive right) const override;
private:
    const Physics& physics_;
    bool entropyFix_;
};
}
