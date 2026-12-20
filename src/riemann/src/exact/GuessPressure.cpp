#include "GuessPressure.h"

double pvrs_pressure(
    double rhoL, double uL, double pL, double aL,
    double rhoR, double uR, double pR, double aR
) {
    return std::max(
        std::numeric_limits<double>::min(),
        0.5 * (pL + pR)
        - 0.125 * (uR - uL)
        * (rhoL + rhoR) * (aL + aR)
    );
}

double trrs_pressure(
    double uL, double pL, double aL,
    double uR, double pR, double aR,
    double gamma
) {
    const double exponent =
        (gamma - 1.0) / (2.0 * gamma);

    const double numerator =
        aL + aR
        - 0.5 * (gamma - 1.0) * (uR - uL);

    const double denominator =
        aL / std::pow(pL, exponent)
        + aR / std::pow(pR, exponent);

    return std::pow(
        numerator / denominator,
        1.0 / exponent
    );
}


double tsrs_pressure(
    double rhoL, double uL, double pL,
    double rhoR, double uR, double pR,
    double gamma,
    double pPV
) {
    const double AL =
        2.0 / ((gamma + 1.0) * rhoL);

    const double AR =
        2.0 / ((gamma + 1.0) * rhoR);

    const double BL =
        (gamma - 1.0) * pL / (gamma + 1.0);

    const double BR =
        (gamma - 1.0) * pR / (gamma + 1.0);

    const double gL = std::sqrt(AL / (pPV + BL));
    const double gR = std::sqrt(AR / (pPV + BR));

    return std::max(
        std::numeric_limits<double>::min(),
        (gL * pL + gR * pR - (uR - uL))
        / (gL + gR)
    );
}

double guess_pressure(
    double rhoL, double uL, double pL, double aL,
    double rhoR, double uR, double pR, double aR,
    double gamma
) {
    const double pPV = pvrs_pressure(
        rhoL, uL, pL, aL,
        rhoR, uR, pR, aR
    );

    const double trrs = trrs_pressure(
        uL, pL, aL,
        uR, pR, aR,
        gamma
    );

    const double pMin = std::min(pL, pR);
    const double pMax = std::max(pL, pR);

    if (pMax / pMin <= 2.0 &&
        pPV >= pMin && pPV <= pMax) {
        return pPV;
    }

    if (pPV < pMin) {
        return trrs;
    }

    return tsrs_pressure(
        rhoL, uL, pL,
        rhoR, uR, pR,
        gamma, pPV
    );
}