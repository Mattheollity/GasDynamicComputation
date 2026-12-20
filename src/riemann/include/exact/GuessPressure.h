
#pragma once

namespace gasdynamics::riemann {

double guess_pressure(
    double rhoL, double uL, double pL, double aL,
    double rhoR, double uR, double pR, double aR,
    double gamma
);

}
