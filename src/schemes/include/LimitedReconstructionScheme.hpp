#pragma once
#include "Scheme.hpp"
namespace cfd {
class LimitedReconstructionScheme final : public Scheme {
public:
    using Scheme::Scheme;
    void evaluate(Step& step) const override;
};
}
