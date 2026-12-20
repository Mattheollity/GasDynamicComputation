
#include "ExactRiemannSolver.h"
#include "GuessPressure.h"
#include "WaveFunction.h"
#include "PhysicsFunctions.h"
#include "IdealGasEOS.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace gasdynamics::riemann {

namespace {

double solve_pressure(
    double guess,
    double rhoL, double uL, double pL, double aL,
    double rhoR, double uR, double pR, double aR,
    double gamma,
    double tolerance,
    int maxIterations,
    int& iterations
) {
    const auto evaluate = [&](double p) {
        const auto left =
            wave_function(p, rhoL, pL, aL, gamma);

        const auto right =
            wave_function(p, rhoR, pR, aR, gamma);

        return WaveFunction{
            left.value + right.value + uR - uL,
            left.derivative + right.derivative
        };
    };

    double lower = 0.0;
    double upper = std::max({guess, pL, pR});

    while (evaluate(upper).value < 0.0) {
        upper *= 2.0;

        if (!std::isfinite(upper)) {
            throw std::runtime_error(
                "Unable to bracket pressure"
            );
        }
    }

    double p = guess;

    if (!std::isfinite(p) ||
        p <= lower || p >= upper) {
        p = 0.5 * upper;
    }

    iterations = 0;

    for (int i = 0; i < maxIterations; ++i) {
        const auto f = evaluate(p);

        if (f.value == 0.0) {
            return p;
        }

        if (f.value > 0.0) {
            upper = p;
        } else {
            lower = p;
        }

        double next =
            std::numeric_limits<double>::quiet_NaN();

        if (std::isfinite(f.derivative) &&
            f.derivative > 0.0) {
            next = p - f.value / f.derivative;
        }

        if (!std::isfinite(next) ||
            next <= lower ||
            next >= upper) {
            next = lower + 0.5 * (upper - lower);
        }

        if (next <= 0.0) {
            throw std::runtime_error(
                "Unable to maintain positive pressure"
            );
        }

        const double change =
            2.0 * std::abs(next - p) / (next + p);

        p = next;
        ++iterations;

        if (change < tolerance) {
            return p;
        }
    }

    throw std::runtime_error(
        "Pressure iteration did not converge"
    );
}

double star_density(
    double rho,
    double p,
    double pStar,
    double gamma
) {
    if (pStar <= p) {
        return rho * std::pow(
            pStar / p,
            1.0 / gamma
        );
    }

    const double ratio = pStar / p;
    const double c =
        (gamma - 1.0) / (gamma + 1.0);

    return rho * (ratio + c) / (c * ratio + 1.0);
}

Wave make_wave(
    bool left,
    double u,
    double p,
    double a,
    double pStar,
    double uStar,
    double gamma
) {
    if (pStar > p) {
        const double sign = left ? -1.0 : 1.0;

        const double speed =
            u + sign * a * std::sqrt(
                (gamma + 1.0) / (2.0 * gamma)
                * (pStar / p)
                + (gamma - 1.0) / (2.0 * gamma)
            );

        return {
            WaveType::Shock,
            speed,
            speed
        };
    }

    const double aStar =
        a * std::pow(
            pStar / p,
            (gamma - 1.0) / (2.0 * gamma)
        );

    if (left) {
        return {
            WaveType::Rarefaction,
            u - a,
            uStar - aStar
        };
    }

    return {
        WaveType::Rarefaction,
        u + a,
        uStar + aStar
    };
}

}

ExactRiemannSolver::ExactRiemannSolver(
    const physics::IEquationOfState& eos,
    const ExactSolverSettings& settings
)
    : eos_(eos),
      settings_(settings)
{
    if (dynamic_cast<const physics::IdealGasEOS*>(&eos_)
        == nullptr) {
        throw std::invalid_argument(
            "Exact solver requires IdealGasEOS"
        );
    }

    if (!std::isfinite(settings_.tolerance) ||
        settings_.tolerance <= 0.0 ||
        settings_.max_iterations <= 0) {
        throw std::invalid_argument(
            "Invalid solver settings"
        );
    }
}

ExactRiemannSolution ExactRiemannSolver::solve_exact(
    const RiemannProblem& problem
) const {
    if (problem.normal_direction != 1 &&
        problem.normal_direction != -1) {
        throw std::invalid_argument(
            "Invalid normal direction"
        );
    }

    const auto& L = problem.states[
        problem.normal_direction == 1 ? 0 : 1
    ];

    const auto& R = problem.states[
        problem.normal_direction == 1 ? 1 : 0
    ];

    const auto& eos =
        static_cast<const physics::IdealGasEOS&>(eos_);

    const double gamma = eos.gamma();

    const double rhoL = L.density();
    const double rhoR = R.density();

    const double uL = L.velocity();
    const double uR = R.velocity();

    const double pL = eos.pressure(L);
    const double pR = eos.pressure(R);

    const double aL = eos.sound_speed(L);
    const double aR = eos.sound_speed(R);

    if (uR - uL >=
        2.0 * (aL + aR) / (gamma - 1.0)) {
        throw std::domain_error(
            "Vacuum occurs in Riemann problem"
        );
    }

    const double guess = guess_pressure(
        rhoL, uL, pL, aL,
        rhoR, uR, pR, aR,
        gamma
    );

    int iterations = 0;

    const double pStar = solve_pressure(
        guess,
        rhoL, uL, pL, aL,
        rhoR, uR, pR, aR,
        gamma,
        settings_.tolerance,
        settings_.max_iterations,
        iterations
    );

    const double fL = wave_function(
        pStar, rhoL, pL, aL, gamma
    ).value;

    const double fR = wave_function(
        pStar, rhoR, pR, aR, gamma
    ).value;

    const double uStar =
        0.5 * (uL + uR + fR - fL);

    const double rhoStarL = star_density(
        rhoL, pL, pStar, gamma
    );

    const double rhoStarR = star_density(
        rhoR, pR, pStar, gamma
    );

    const auto LS =
        physics::GasState::from_primitive(
            rhoStarL, uStar, pStar, eos_
        );

    const auto RS =
        physics::GasState::from_primitive(
            rhoStarR, uStar, pStar, eos_
        );

    const auto leftWave = make_wave(
        true, uL, pL, aL,
        pStar, uStar, gamma
    );

    const auto rightWave = make_wave(
        false, uR, pR, aR,
        pStar, uStar, gamma
    );

    return ExactRiemannSolution{
        {L, R},
        {LS, RS},
        {leftWave, rightWave},
        pStar,
        uStar,
        uStar,
        gamma,
        guess,
        iterations
    };
}

physics::Flux ExactRiemannSolver::solve(
    const RiemannProblem& problem
) const {
    const auto solution = solve_exact(problem);

    const auto state = solution.sample(0.0);

    auto flux = physics::physical_flux(state, eos_);

    if (problem.normal_direction == -1) {
        flux.mass = -flux.mass;
        flux.momentum = -flux.momentum;
        flux.energy = -flux.energy;
    }

    return flux;
}

}
