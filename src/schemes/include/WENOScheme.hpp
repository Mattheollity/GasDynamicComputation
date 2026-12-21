#pragma once
#include "Scheme.hpp"
namespace cfd {
class WENOScheme final : public Scheme {
public:
    using Scheme::Scheme;
    void evaluate(Step& step) const override;
};
}
