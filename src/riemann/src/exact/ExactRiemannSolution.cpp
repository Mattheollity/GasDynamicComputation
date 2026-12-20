
#include "ExactRiemannSolution.h"
#include "IdealGasEOS.h"

#include <cmath>

namespace gasdynamics::riemann {

namespace {

physics::GasState sample_shock(
    double S,
    bool left,
    const ExactRiemannSolution& solution
) {
    const int i = left ? 0 : 1;

    const auto& initial = solution.initial_states[i];
    const auto& star = solution.star_states[i];
    const double speed = solution.waves[i].head_speed;

    if (left) {
        return S <= speed ? initial : star;
    }

    return S >= speed ? initial : star;
}

physics::GasState sample_rarefaction(
    double S,
    bool left,
    const ExactRiemannSolution& solution,
    const physics::IdealGasEOS& eos
) {
    const int i = left ? 0 : 1;
    const double sign = left ? 1.0 : -1.0;

    const auto& initial = solution.initial_states[i];
    const auto& star = solution.star_states[i];
    const auto& wave = solution.waves[i];

    if (left) {
        if (S <= wave.head_speed) {
            return initial;
        }

        if (S >= wave.tail_speed) {
            return star;
        }
    } else {
        if (S >= wave.head_speed) {
            return initial;
        }

        if (S <= wave.tail_speed) {
            return star;
        }
    }

    const double gamma = solution.gamma;
    const double a0 = eos.sound_speed(initial);
    const double u0 = initial.velocity();

    const double u =
        2.0 / (gamma + 1.0) *
        (0.5 * (gamma - 1.0) * u0 + S + sign * a0);

    const double a =
        2.0 / (gamma + 1.0) *
        (a0 + sign * 0.5 * (gamma - 1.0) * (u0 - S));

    const double ratio = a / a0;

    const double rho =
        initial.density() *
        std::pow(ratio, 2.0 / (gamma - 1.0));

    const double p =
        eos.pressure(initial) *
        std::pow(ratio, 2.0 * gamma / (gamma - 1.0));

    return physics::GasState::from_primitive(
        rho, u, p, eos
    );
}

}

physics::GasState ExactRiemannSolution::sample(
    double S
) const {
    const physics::IdealGasEOS eos(gamma, 1.0);

    const bool left = S <= contact_speed;
    const int i = left ? 0 : 1;

    if (waves[i].type == WaveType::Shock) {
        return sample_shock(S, left, *this);
    }

    return sample_rarefaction(S, left, *this, eos);
}

}
