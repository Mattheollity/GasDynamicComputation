#include <Parallel.hpp>
#include <stdexcept>
#ifdef CFD_OPENMP
#include <omp.h>
#endif
namespace cfd {
Parallel::Parallel(int threads) : threads_(threads) {
    if (threads <= 0) throw std::invalid_argument("threads must be positive");
#ifdef CFD_OPENMP
    omp_set_num_threads(threads_);
#endif
}
void Parallel::exchange(SimulationState&, const Mesh&) const {}
double Parallel::minimum(double value) const { return value; }
int Parallel::threads() const { return threads_; }
}
