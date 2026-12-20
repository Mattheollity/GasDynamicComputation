#include "ExactRiemannSolver.h"
#include "IdealGasEOS.h"
#include "PhysicsFunctions.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

struct WaveFunction {
    double value;
    double derivative;
};

WaveFunction shock_wave_function(
    double p,
    double rho,
    double pK,
    double gamma
) {
    const double A =
        2.0 / ((gamma + 1.0) * rho);

    const double B =
        (gamma - 1.0) * pK / (gamma + 1.0);

    const double root =
        std::sqrt(A / (p + B));

    return {
        (p - pK) * root,
        root * (1.0 - 0.5 * (p - pK) / (p + B))
    };
}

WaveFunction rarefaction_wave_function(
    double p,
    double rho,
    double pK,
    double aK,
    double gamma
) {
    const double exponent =
        (gamma - 1.0) / (2.0 * gamma);

    const double ratio = p / pK;

    return {
        2.0 * aK / (gamma - 1.0) *
            (std::pow(ratio, exponent) - 1.0),

        std::pow(
            ratio,
            -(gamma + 1.0) / (2.0 * gamma)
        ) / (rho * aK)
    };
}

WaveFunction wave_function(
    double p,
    double rho,
    double pK,
    double aK,
    double gamma
) {
    if (p > pK) {
        return shock_wave_function(
            p, rho, pK, gamma
        );
    }

    return rarefaction_wave_function(
        p, rho, pK, aK, gamma
    );
}