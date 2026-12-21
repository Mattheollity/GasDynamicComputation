#pragma once
#include "Scheme.hpp"
namespace cfd {
class LimitedReconstructionScheme final : public Scheme {
public:
    using Scheme::Scheme;
    void evaluate(Step& step) const override;
    std::size_t passes() const { return passes_; }
private:
    mutable std::size_t passes_=0;
};
}
