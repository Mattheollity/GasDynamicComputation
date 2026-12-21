#pragma once
#include "Riemann.hpp"
namespace cfd {
class OsherRiemann final : public Riemann {
public:
    explicit OsherRiemann(const Physics& physics):physics_(physics){}
    Conservative interfaceFlux(Primitive left,Primitive right) const override;
private:
    const Physics& physics_;
};
}
