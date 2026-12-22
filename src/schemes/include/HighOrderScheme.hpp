#pragma once
#include "Scheme.hpp"
#include "Reconstruction.hpp"
#include <string>

namespace cfd {
struct HighOrderTimings {
    double characteristics = 0, reconstruction = 0, flux = 0;
};
class HighOrderScheme : public Scheme {
public:
    HighOrderScheme(const Physics& physics, const Riemann& riemann,
                    ReconstructionMethod method, bool characteristic = true);
    void evaluate(Step& step) const override;
    void writeDiagnostics(SimulationState& state, const Mesh& mesh, const Boundary& boundary,
                          const std::string& path) const;
    void enableProfiling() { profiling_ = true; }
    HighOrderTimings timings() const { return timings_; }
private:
    ReconstructionMethod method_;
    bool characteristic_;
    bool profiling_ = false;
    mutable HighOrderTimings timings_;
};
}
