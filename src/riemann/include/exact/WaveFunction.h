
#pragma once

namespace gasdynamics::riemann {

struct WaveFunction {
    double value;
    double derivative;
};

WaveFunction wave_function(
    double p,
    double rho,
    double pK,
    double aK,
    double gamma
);

}
