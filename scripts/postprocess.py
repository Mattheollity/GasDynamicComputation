"""Exam result table and plots. Reads completed runs only; never runs a solver."""
import argparse
import csv
import json
import math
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
    row.update(variables=config.get("variables", "characteristic"), dt_mode=config.get("dt_mode", "cfl"),
               profile_parts=info.get("profile_parts") == "true", directory=directory)
    if row["profile_parts"]:
        for key in ("characteristics_s", "reconstruction_s", "flux_s"):
            row[key] = float(info[key])
    return row, profile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=Path("results/raw"))
    parser.add_argument("--results", type=Path, default=Path("results"))
    args = parser.parse_args()
    runs = [read_run(p) for p in sorted(args.raw.rglob("run_info.txt"))]
    if not runs:
        parser.error("no completed exam runs")
    profiling = [r for r, _ in runs if r["profile_parts"]]
    runs = [(r, p) for r, p in runs if not r["profile_parts"]]
    rows = [row for row, _ in runs]
    def canonical(r):
        return r["variables"] == "characteristic" and not (
            r["scheme"] == "weno5" and r["test"] == "smooth" and r["dt_mode"] == "cfl")
    def label(r):
        extra = ("/" + r["variables"] if r["variables"] != "characteristic" else "")
        if r["scheme"] == "weno5" and r["test"] == "smooth":
            extra += "/" + r["dt_mode"]
        return r["scheme"] + "/" + r["flux"] + extra
    args.results.mkdir(parents=True, exist_ok=True)
    compare = args.results / "compare"
    compare.mkdir(exist_ok=True)
    with (args.results / "table.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(r for r in rows if canonical(r))

    # Comparison variants have their own table to keep the checker rows unambiguous.
    for scheme in ("eno3", "weno5"):
        folder = args.results / "hw" / scheme
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / "variants.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=(*COLUMNS, "variables", "dt_mode"), extrasaction="ignore")
            writer.writeheader()
            writer.writerows(r for r in rows if r["scheme"] == scheme)
    if profiling:
        with (compare / "high_order_profile.csv").open("w", newline="") as stream:
            fields = (*COLUMNS, "characteristics_s", "reconstruction_s", "flux_s")
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(profiling)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for test in ("smooth", "sod"):
        fig, ax = plt.subplots()
        labels = sorted({label(r) for r in rows if r["test"] == test})
        if not labels:
            plt.close(fig)
            continue
        for name in labels:
            selected = sorted((r for r in rows if r["test"] == test and label(r) == name),
                              key=lambda r: r["N"])
            ax.loglog([r["cpu_s"] for r in selected], [r["L1"] for r in selected],
                      "o-", label=name)
        ax.set(xlabel="Time, s", ylabel="L1 density error")
        ax.legend()
        fig.tight_layout()
        fig.savefig(compare / f"work_precision_{test}.png", dpi=150)
        plt.close(fig)

    # Observed order on every test from neighbouring mesh sizes.
    with (compare / "orders.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("test", "method", "N_coarse", "N_fine", "order"))
        for test, name in sorted({(r["test"], label(r)) for r in rows}):
            selected = sorted((r for r in rows if r["test"] == test and label(r) == name), key=lambda r:r["N"])
            for a, b in zip(selected, selected[1:]):
                if a["N"] != b["N"] and min(a["L1"], b["L1"]) > 0:
                    writer.writerow((test, name, a["N"], b["N"],
                                     math.log(a["L1"]/b["L1"])/math.log(b["N"]/a["N"])))
    for test in sorted({r["test"] for r in rows}):
        fig, ax = plt.subplots()
        for name in sorted({label(r) for r in rows if r["test"] == test}):
            selected = sorted((r for r in rows if r["test"] == test and label(r) == name), key=lambda r:r["N"])
            ax.loglog([r["N"] for r in selected], [r["L1"] for r in selected], "o-", label=name)
        ax.set(xlabel="N", ylabel="L1 density error")
        ax.legend()
        fig.tight_layout()
        fig.savefig(compare / f"convergence_{test}.png", dpi=150)
        plt.close(fig)

    for row, profile in runs:
        test = row["test"]
        group = (args.results / "hw" / row["scheme"] if row["scheme"] in ("eno3", "weno5")
                 else args.results / ("toro" if test.startswith("toro") else test))
        group.mkdir(exist_ok=True)
        diagnostics = row["directory"] / "reconstruction.csv"
        has_weights = diagnostics.exists()
        fig, axes = plt.subplots(4 if has_weights else 3, 1, sharex=True, figsize=(7, 9))
        x = [float(p["x"]) for p in profile]
        for ax, key in zip(axes, ("rho", "u", "p")):
            ax.plot(x, [float(p[key]) for p in profile], label="numerical")
            ax.plot(x, [float(p[key + "_exact"]) for p in profile], "--", label="exact")
            ax.set_ylabel(key)
        axes[0].legend()
        if has_weights:
            with diagnostics.open() as stream:
                weights = list(csv.DictReader(stream))
            axes[-1].stackplot(x, *([float(w[k]) for w in weights] for k in ("S0", "S1", "S2")),
                               labels=("S0", "S1", "S2"), step="mid")
            axes[-1].set(ylabel="Density weights", ylim=(0, 1))
            axes[-1].legend(loc="upper right", ncol=3)
        axes[-1].set_xlabel("x")
        fig.tight_layout()
        fig.savefig(group / f'{test}_{row["scheme"]}_{row["flux"]}_N{row["N"]}_C{row["CFL"]}_{row["variables"]}_{row["dt_mode"]}.png', dpi=120)
        plt.close(fig)
    # Machine information is recorded on the compute node by the run script.
    if not (compare / "machine.txt").exists():
        print("Warning: machine.txt must describe the compute node, not the plotting node.")
    print(f"Processed {len(rows)} runs")


if __name__ == "__main__":
    main()
