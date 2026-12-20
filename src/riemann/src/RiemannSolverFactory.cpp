
#include "RiemannSolverFactory.h"

#include <stdexcept>
#include <utility>

namespace gasdynamics::riemann {

void RiemannSolverFactory::register_solver(
    const std::string& name,
    RSCreator creator
) {
    if (name.empty() || !creator) {
        throw std::invalid_argument(
            "Invalid solver registration"
        );
    }

    auto result = creators_.emplace(
        name,
        std::move(creator)
    );

    if (!result.second) {
        throw std::invalid_argument(
            "Solver already registered: " + name
        );
    }
}

std::unique_ptr<IRiemannSolver> RiemannSolverFactory::create(
    const std::string& name,
    const physics::IEquationOfState& eos
) const {
    auto it = creators_.find(name);

    if (it == creators_.end()) {
        throw std::invalid_argument(
            "Unknown Riemann solver: " + name
        );
    }

    return it->second(eos);
}

}
