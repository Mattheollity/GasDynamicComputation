import argparse
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def profiles(root, destination):
    plotted = 0
    for case in (f"toro{index}" for index in range(1, 6)):
        data = {}
        for scheme in ("godunov", "gk", "gkr", "vnr"):
            file = root / "profiles" / case / scheme / "n200_cfl0.45" / "profile_final.csv"
            if not file.is_file():
                continue
            with file.open(newline="") as stream:
                data[scheme] = list(csv.DictReader(stream))
        if not data:
            continue
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
        for scheme, rows in data.items():
            for axis, variable in zip(axes.flat, ("rho", "u", "p", "e")):
                axis.plot([float(row["x"]) for row in rows],
                          [float(row[variable]) for row in rows], label=scheme, linewidth=1)
        for axis, variable in zip(axes.flat, ("rho_exact", "u_exact", "p_exact", "e_exact")):
            rows = next(iter(data.values()))
            exact = [float(row["p_exact"]) / (0.4 * float(row["rho_exact"]))
                     if variable == "e_exact" else float(row[variable]) for row in rows]
            axis.plot([float(row["x"]) for row in rows], exact,
                      color="black", linestyle="--", label="exact")
        for axis, name in zip(axes.flat, ("Density", "Velocity", "Pressure", "Specific internal energy")):
            axis.set_title(name)
            axis.set_xlabel("x")
            axis.legend(fontsize=8)
        fig.suptitle(case)
        fig.savefig(destination / f"profiles_{case}.png", dpi=150)
        plt.close(fig)
        plotted += 1
    return plotted


def convergence(root, destination):
    file = root / "results.csv"
    if not file.is_file():
        return 0
    with file.open(newline="") as stream:
        data = list(csv.DictReader(stream))
    plotted = 0
    for study in ("smooth", "order"):
        groups = {}
        for row in data:
            if row["study"] != study or row["status"] != "ok":
                continue
            key = (row["case"], row["scheme"], row["cfl"])
            groups.setdefault(key, []).append(row)
        cases = sorted({case for case, scheme, cfl in groups})
        for case in cases:
            fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
            displayed = 0
            for (name, scheme, cfl), rows in sorted(groups.items()):
                if name != case:
                    continue
                ordered = sorted(rows, key=lambda row: int(row["cells"]))
                ax.loglog([int(row["cells"]) for row in ordered],
                          [float(row["l1_density"]) for row in ordered], "o-",
                          label=f"{scheme} CFL={cfl}")
                displayed += 1
            if displayed:
                ax.set(xlabel="N", ylabel="Density L1 error", title=f"{study}: {case}")
                ax.grid(True, which="both", alpha=0.2)
                ax.legend(fontsize=8)
                fig.savefig(destination / f"convergence_{study}_{case}.png", dpi=150)
                plotted += 1
            plt.close(fig)
    return plotted


def cfl_plots(root, destination):
    file = root / "results.csv"
    if not file.is_file():
        return 0
    with file.open(newline="") as stream:
        data = list(csv.DictReader(stream))
    count = 0
    for case in (f"toro{index}" for index in range(1, 6)):
        fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
        displayed = 0
        for scheme in ("godunov", "gk", "gkr", "vnr"):
            rows = sorted((row for row in data if row["study"] == "cfl"
                           and row["case"] == case and row["scheme"] == scheme
                           and row["cells"] == "400" and row["status"] == "ok"),
                          key=lambda row: float(row["cfl"]))
            if not rows:
                continue
            for axis, metric in zip(axes, ("l1_density", "tv_excess")):
                axis.plot([float(row["cfl"]) for row in rows],
                          [float(row[metric]) for row in rows], "o-", label=scheme)
            displayed += 1
        if displayed:
            axes[0].set(ylabel="L1 density error", xlabel="CFL")
            axes[1].set(ylabel="TV excess", xlabel="CFL")
            for axis in axes:
                axis.legend()
                axis.grid(alpha=0.2)
            fig.suptitle(f"CFL study: {case}, N=400")
            fig.savefig(destination / f"cfl_{case}.png", dpi=150)
            count += 1
        plt.close(fig)
    return count


def cost_plots(root, destination):
    file = root / "results.csv"
    if not file.is_file():
        return 0
    with file.open(newline="") as stream:
        data = list(csv.DictReader(stream))
    count = 0
    for case in ("smooth", "toro1"):
        fig, axis = plt.subplots(figsize=(8, 5), layout="constrained")
        displayed = 0
        for scheme in ("godunov", "gk", "gkr", "vnr"):
            rows = sorted((row for row in data if row["study"] == "benchmark"
                          and row["case"] == case and row["scheme"] == scheme
                          and row["status"] == "ok"), key=lambda row: int(row["cells"]))
            if not rows:
                continue
            axis.loglog([float(row["compute_seconds"]) for row in rows],
                        [float(row["l1_density"]) for row in rows], "o-", label=scheme)
            displayed += 1
        if displayed:
            axis.set(xlabel="Compute time, seconds", ylabel="L1 density error",
                     title=f"Accuracy vs cost: {case}")
            axis.grid(True, which="both", alpha=0.2)
            axis.legend()
            fig.savefig(destination / f"cost_{case}.png", dpi=150)
            count += 1
        plt.close(fig)
    return count


def main():
    parser = argparse.ArgumentParser(description="Plot CFDToolkit results after study.py summarize")
    parser.add_argument("--input", type=pathlib.Path, default=pathlib.Path("study_results"))
    parser.add_argument("--output", type=pathlib.Path, default=pathlib.Path("study_plots"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    count = (profiles(args.input, args.output) + convergence(args.input, args.output)
             + cfl_plots(args.input, args.output) + cost_plots(args.input, args.output))
    print(f"Generated {count} plots in {args.output}")


if __name__ == "__main__":
    main()
