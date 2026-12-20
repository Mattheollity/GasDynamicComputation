#pragma once
#include "Scheme.hpp"
namespace cfd {
class GodunovKolganScheme final : public Scheme {
public:
    using Scheme::Scheme;
    void evaluate(Step& step) const override;
};
}
