#include "Scheme.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#ifdef CFD_OPENMP
#include <omp.h>
#endif
namespace cfd {
Scheme::Scheme(const Physics& physics, const Riemann& riemann) : physics_(physics), riemann_(riemann) {}
// CHECK: CFL_DT
double Scheme::stableDt(const Mesh& mesh, const SimulationState& state, double cfl) const {
    double result = 1e300;
    for (int i = 0; i < mesh.cells(); ++i) {
        const Primitive gas = physics_.primitive({state.density[i], state.momentum[i], state.energy[i]});
        result = std::min(result, cfl * mesh.dx(i) / (std::abs(gas.velocity) + physics_.soundSpeed(gas)));
    }
    return result;
}
std::size_t Scheme::solve(ComputationTask& task) const {
    Mesh& mesh = task.mesh;
    SimulationState& state = task.state;
    const SolveParameters& p = task.parameters;
    std::size_t steps = 0;
    double previousDt=0;
    if (!std::isfinite(p.startTime) || !std::isfinite(p.endTime) || p.endTime < p.startTime ||
        !std::isfinite(p.minDt) || !std::isfinite(p.maxDt) || p.minDt < 0 || p.maxDt <= 0 ||
        p.minDt > p.maxDt || !std::isfinite(p.cfl) || p.cfl <= 0 || p.threads <= 0)
        throw std::invalid_argument("invalid solve parameters");
#ifndef CFD_OPENMP
    if (p.parallelMode == ParallelMode::OpenMP) throw std::invalid_argument("OpenMP not enabled");
#else
    if (p.parallelMode == ParallelMode::OpenMP) omp_set_num_threads(p.threads);
#endif
    if (p.startupSteps && (!std::isfinite(p.startupCfl) ||
        p.startupCfl <= 0 || p.startupCfl > p.cfl))
        throw std::invalid_argument("invalid startup CFL");
    state.time = p.startTime;
    std::vector<double> targets = p.outputTimes;
    targets.push_back(p.endTime);
    for (double target : targets)
        if (!std::isfinite(target) || target < p.startTime || target > p.endTime)
            throw std::invalid_argument("output time outside solve interval");
    std::sort(targets.begin(), targets.end());
    targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
    if (p.output) p.output->write(mesh, state);
    for (double target : targets) {
        while (state.time < target - 1e-13 * std::max(1.0, std::abs(target))) {
            const double remaining = target - state.time;
            // §17.12 and §18: smaller CFL on the first accepted steps.
            const double cfl = p.stepOffset + steps < p.startupSteps ? p.startupCfl : p.cfl;
            double dt = std::min({stableDt(mesh, state, cfl), p.maxDt, remaining});
            if (!std::isfinite(dt) || dt <= 0 || (dt < p.minDt && remaining > p.minDt))
                throw std::runtime_error("time step below minimum");
            if (!p.retryRejectedSteps) {
                Step step{mesh,state,dt,nullptr,p.stepOffset+steps,previousDt};
                evaluate(step);
            } else {
                // A rejected step must leave both the physical state and the moving mesh unchanged.
                const SimulationState saved = state;
                std::vector<double> faces;
                if (!state.mass.empty()) {
                    faces.reserve(static_cast<std::size_t>(mesh.cells()) + 1);
                    for (int i = 0; i <= mesh.cells(); ++i) faces.push_back(mesh.face(i));
                }
                for (;;) {
                    try {
                        Step step{mesh, state, dt, nullptr, p.stepOffset+steps,previousDt};
                        evaluate(step);
                        break;
                    } catch (const std::domain_error&) {
                        state = saved;
                        // Restore in a safe order to avoid transient inverted cells.
                        for (int i = 0; i < static_cast<int>(faces.size()); ++i)
                            if (faces[i] < mesh.face(i)) mesh.move(i, faces[i]);
                        for (int i = static_cast<int>(faces.size())-1; i >= 0; --i)
                            if (faces[i] > mesh.face(i)) mesh.move(i, faces[i]);
                        dt *= 0.5;
                        if (dt <= 0 || dt < p.minDt ||
                            dt < 1e-14 * std::max(1.0, std::abs(state.time)))
                            throw std::runtime_error("step rejected: minimum time step reached");
                    }
                }
            }
            previousDt=dt;
            state.time += dt;
            ++steps;
            if (p.output) p.output->checkpoint(mesh, state, steps);
        }
        state.time = target;
        if (p.output) p.output->write(mesh, state);
    }
    return steps;
}
}
