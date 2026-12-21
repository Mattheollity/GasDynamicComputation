import argparse
import json
import math
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def wave(pressure, state, gamma):
    density, velocity, reference = state
    sound = math.sqrt(gamma * reference / density)
    if pressure <= reference:
        exponent = (gamma - 1) / (2 * gamma)
        return 2 * sound / (gamma - 1) * ((pressure / reference) ** exponent - 1)
    a = 2 / ((gamma + 1) * density)
    b = (gamma - 1) / (gamma + 1) * reference
    return (pressure - reference) * math.sqrt(a / (pressure + b))


def stars(left, right, gamma):
    separation = right[1] - left[1]
    sound_left = math.sqrt(gamma * left[2] / left[0])
    sound_right = math.sqrt(gamma * right[2] / right[0])
    if separation >= 2 * (sound_left + sound_right) / (gamma - 1):
        raise ValueError("vacuum state has no positive star pressure")
    def residual(p):
        return wave(p, left, gamma) + wave(p, right, gamma) + separation
    low = min(left[2], right[2]) * 1e-15
    high = max(left[2], right[2])
    while residual(high) < 0:
        high *= 2
    for iteration in range(160):
        midpoint = (low + high) / 2
        if residual(midpoint) > 0:
            high = midpoint
        else:
            low = midpoint
    pressure = (low + high) / 2
    velocity = 0.5 * (left[1] + right[1] + wave(pressure, right, gamma)
                    - wave(pressure, left, gamma))
    return pressure, velocity


def wave_speeds(state, pressure, velocity, gamma, side):
    rho, u, p = state
    a = math.sqrt(gamma * p / rho)
    shock = pressure > p
    if side == "left":
        if shock:
            speed = u - a * math.sqrt((gamma + 1) / (2 * gamma) * pressure / p
                                      + (gamma - 1) / (2 * gamma))
            return speed, speed, shock
        return u - a, velocity - a * (pressure / p) ** ((gamma - 1) / (2 * gamma)), shock
    if shock:
        speed = u + a * math.sqrt((gamma + 1) / (2 * gamma) * pressure / p
                                  + (gamma - 1) / (2 * gamma))
        return speed, speed, shock
    return velocity + a * (pressure / p) ** ((gamma - 1) / (2 * gamma)), u + a, shock


def density_star(state, pressure, gamma):
    rho, velocity, p = state
    ratio = pressure / p
    if pressure <= p:
        return rho * ratio ** (1 / gamma)
    alpha = (gamma - 1) / (gamma + 1)
    return rho * (ratio + alpha) / (alpha * ratio + 1)


def sample(left, right, gamma, pressure, velocity, speed, left_speeds, right_speeds):
    lhead, ltail, lshock = left_speeds
    rtail, rhead, rshock = right_speeds
    if speed <= velocity:
        if speed <= lhead:
            return left[0]
        if lshock or speed >= ltail:
            return density_star(left, pressure, gamma)
        a = math.sqrt(gamma * left[2] / left[0])
        sound = 2 / (gamma + 1) * (a + (gamma - 1) / 2 * (left[1] - speed))
        return left[0] * (sound / a) ** (2 / (gamma - 1))
    if speed >= rhead:
        return right[0]
    if rshock or speed <= rtail:
        return density_star(right, pressure, gamma)
    a = math.sqrt(gamma * right[2] / right[0])
    sound = 2 / (gamma + 1) * (a - (gamma - 1) / 2 * (right[1] - speed))
    return right[0] * (sound / a) ** (2 / (gamma - 1))


def plot_diagrams(config, destination):
    left = config["left"]
    right = config["right"]
    gamma = config["gamma"]
    split = config["split"]
    end = config["end_time"]
    xmin = config["x_min"]
    xmax = config["x_max"]
    pressure, velocity = stars(left, right, gamma)
    l = wave_speeds(left, pressure, velocity, gamma, "left")
    r = wave_speeds(right, pressure, velocity, gamma, "right")
    name = config["case"]
    paxis = np.geomspace(min(left[2], right[2], pressure) * 0.05,
                         max(left[2], right[2], pressure) * 12, 500)
    fig, axis = plt.subplots(figsize=(8, 5), layout="constrained")
    for state, sign, label, color in ((left, -1, "left wave", "tab:blue"),
                                      (right, 1, "right wave", "tab:orange")):
        for shock, linestyle in ((False, "--"), (True, "-")):
            xvalues = [state[1] + sign * wave(float(p), state, gamma) if (p > state[2]) == shock
                       else float("nan") for p in paxis]
            axis.plot(xvalues, paxis, linestyle=linestyle, color=color,
                      label=label if shock else None)
    axis.scatter([left[1], right[1], velocity], [left[2], right[2], pressure], color="black", s=28)
    for x, y, text in ((left[1], left[2], "L"), (right[1], right[2], "R"),
                       (velocity, pressure, "star")):
        axis.annotate(text, (x, y), xytext=(5, 5), textcoords="offset points")
    if max(left[2], right[2], pressure) / min(left[2], right[2], pressure) > 50:
        axis.set_yscale("log")
    axis.set(xlabel="Velocity u", ylabel="Pressure p", title=f"{name}: p-u diagram")
    axis.grid(alpha=0.2)
    axis.legend()
    fig.savefig(destination / f"pu_{name}.png", dpi=150)
    plt.close(fig)

    x = np.linspace(xmin, xmax, 500)
    t = np.linspace(0, end, 180)
    rho = np.empty((len(t), len(x)))
    for ti, instant in enumerate(t):
        for xi, position in enumerate(x):
            rho[ti, xi] = (left[0] if position < split else right[0]) if instant == 0 else sample(
                left, right, gamma, pressure, velocity, (position - split) / instant, l, r)
    fig, axis = plt.subplots(figsize=(9, 5), layout="constrained")
    figure = axis.pcolormesh(x, t, rho, shading="auto", cmap="viridis")
    fig.colorbar(figure, ax=axis, label="Exact density")
    def line(speed, linestyle, label):
        axis.plot(split + speed * t, t, color="white", linewidth=1.3,
                  linestyle=linestyle, label=label)
    if l[2]:
        line(l[0], "-", "left shock")
    else:
        for speed in np.linspace(l[0], l[1], 7):
            line(speed, ":" if speed not in (l[0], l[1]) else "-", "left fan")
    line(velocity, "--", "contact")
    if r[2]:
        line(r[0], "-", "right shock")
    else:
        for speed in np.linspace(r[0], r[1], 7):
            line(speed, ":" if speed not in (r[0], r[1]) else "-", "right fan")
    axis.set(xlim=(xmin, xmax), ylim=(0, end), xlabel="x", ylabel="time",
             title=f"{name}: x-t wave structure")
    fig.savefig(destination / f"xt_{name}.png", dpi=150)
    plt.close(fig)
    print(f"{name}: p_star={pressure:.8g} u_star={velocity:.8g}")


def main():
    parser = argparse.ArgumentParser(description="Plot exact Riemann x-t and p-u diagrams")
    parser.add_argument("--input", type=pathlib.Path, default=pathlib.Path("study_results"))
    parser.add_argument("--output", type=pathlib.Path, default=pathlib.Path("study_plots"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for file in sorted(args.input.glob("profiles/toro*/godunov/n200_cfl0.45/effective_config.json")):
        plot_diagrams(json.loads(file.read_text(encoding="utf-8")), args.output)


if __name__ == "__main__":
    main()
