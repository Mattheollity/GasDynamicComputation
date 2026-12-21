"""Exam result table and plots. Reads completed runs only; never runs a solver."""
import argparse
import csv
import json
from pathlib import Path


COLUMNS = ("scheme", "flux", "test", "N", "CFL", "t_end", "L1", "Linf",
           "cpu_s", "steps", "TV_growth")


def read_run(info_path):
    directory = info_path.parent
    config = json.loads((directory / "effective_config.json").read_text())
    info = dict(line.split("=", 1) for line in info_path.read_text().splitlines())
    with (directory / "profile_final.csv").open() as stream:
        profile = list(csv.DictReader(stream))
    errors = [abs(float(p["rho"]) - float(p["rho_exact_average"])) for p in profile]
    n = config["cells"]
    if config["scheme"].startswith("cross_"):
        with (directory / "nodes_final.csv").open() as stream:
            nodes = [float(p["x"]) for p in csv.DictReader(stream)]
        weights = [b - a for a, b in zip(nodes, nodes[1:])]
    else:
        weights = [(config["x_max"] - config["x_min"]) / n] * n
    row = dict(scheme=config["scheme"], flux=config["solver"], test=config["case"],
               N=n, CFL=config["cfl"], t_end=config["end_time"],
               L1=sum(e * dx for e, dx in zip(errors, weights)), Linf=max(errors),
               cpu_s=float(info["cpu_s"]), steps=int(info["steps"]), TV_growth="")
    return row, profile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=Path("results/raw"))
    parser.add_argument("--results", type=Path, default=Path("results"))
    args = parser.parse_args()
    runs = [read_run(p) for p in sorted(args.raw.rglob("run_info.txt"))]
    if not runs:
        parser.error("no completed exam runs")
    rows = [row for row, _ in runs]
    args.results.mkdir(parents=True, exist_ok=True)
    compare = args.results / "compare"
    compare.mkdir(exist_ok=True)
    with (args.results / "table.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for test in ("smooth", "sod"):
        fig, ax = plt.subplots()
        schemes = sorted({(r["scheme"], r["flux"]) for r in rows if r["test"] == test})
        if not schemes:
            plt.close(fig)
            continue
        for scheme, flux in schemes:
            selected = sorted((r for r in rows if r["test"] == test and
                               (r["scheme"], r["flux"]) == (scheme, flux)), key=lambda r: r["N"])
            ax.loglog([r["cpu_s"] for r in selected], [r["L1"] for r in selected],
                      "o-", label=f"{scheme}/{flux}")
        ax.set(xlabel="Time, s", ylabel="L1 density error")
        ax.legend()
        fig.tight_layout()
        fig.savefig(compare / f"work_precision_{test}.png", dpi=150)
        plt.close(fig)

    for row, profile in runs:
        test = row["test"]
        group = args.results / ("toro" if test.startswith("toro") else test)
        group.mkdir(exist_ok=True)
        fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7, 8))
        x = [float(p["x"]) for p in profile]
        for ax, key in zip(axes, ("rho", "u", "p")):
            ax.plot(x, [float(p[key]) for p in profile], label="numerical")
            ax.plot(x, [float(p[key + "_exact"]) for p in profile], "--", label="exact")
            ax.set_ylabel(key)
        axes[0].legend()
        axes[-1].set_xlabel("x")
        fig.tight_layout()
        fig.savefig(group / f'{test}_{row["scheme"]}_{row["flux"]}_N{row["N"]}_C{row["CFL"]}.png', dpi=120)
        plt.close(fig)
    # Machine information is recorded on the compute node by the run script.
    if not (compare / "machine.txt").exists():
        print("Warning: machine.txt must describe the compute node, not the plotting node.")
    print(f"Processed {len(rows)} runs")


if __name__ == "__main__":
    main()
