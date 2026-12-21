#pragma once
#include <Physics.hpp>
#include <Mesh.hpp>
namespace cfd {
class Parallel {
public:
    explicit Parallel(int threads = 1);
    void exchange(SimulationState& state, const Mesh& mesh) const;
    double minimum(double value) const;
    int threads() const;
private:
    int threads_;
};
}
