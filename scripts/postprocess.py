"""Exam result table and plots. Reads completed runs only; never runs a solver."""
import argparse
import csv
import json
import math
from exam_controls import write_controls
from exam_conclusions import write_conclusions
from pathlib import Path


COLUMNS = ("scheme", "flux", "test", "N", "CFL", "t_end", "L1", "Linf",
           "cpu_s", "steps", "TV_growth", "startup_cfl", "startup_steps",
           "roe_hll_fallbacks")


def read_run(info_path):
    directory = info_path.parent
    config = json.loads((directory / "effective_config.json").read_text())
    info = dict(line.split("=", 1) for line in info_path.read_text().splitlines())
    with (directory / "profile_final.csv").open() as stream:
        profile = list(csv.DictReader(stream))
    scalar = "L1" in info
    n = config["cells"]
    if scalar:
        l1, linf = float(info["L1"]), float(info["Linf"])
    else:
        errors = [abs(float(p["rho"]) - float(p["rho_exact_average"])) for p in profile]
        if config["scheme"].startswith("cross_"):
            with (directory / "nodes_final.csv").open() as stream:
                nodes = [float(p["x"]) for p in csv.DictReader(stream)]
            weights = [b - a for a, b in zip(nodes, nodes[1:])]
        else:
            weights = [(config["x_max"] - config["x_min"]) / n] * n
        l1, linf = sum(e * dx for e, dx in zip(errors, weights)), max(errors)
    row = dict(scheme=config["scheme"], flux=config["solver"], test=config["case"],
               N=n, CFL=config["cfl"], t_end=config["end_time"],
               L1=l1, Linf=linf, cpu_s=float(info["cpu_s"]), steps=int(info["steps"]),
               TV_growth=info.get("TV_growth", "") if config["case"] != "recon_sin" else "",
               startup_cfl=config.get("startup_cfl", 0),
               startup_steps=config.get("startup_steps", 0),
               roe_hll_fallbacks=info.get("roe_hll_fallbacks", ""),
               scalar=scalar, kappa=config.get("kappa", 1), alternate=config.get("alternate",False),
               energy_form=config.get("energy_form","internal"), passes=info.get("passes",""),
               step_s=info.get("step_s",""))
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
    # One physical run gives both errors on the two disjoint profile regions.
    for row, profile in list(runs):
        if row["test"]=="adv_step":
            errors=[float(p["error"]) for p in profile if float(p["x"])>0.4]
            other=dict(row,test="adv_sin2",L1=sum(errors)/row["N"],Linf=max(errors))
            runs.append((other,profile))
    args.results.mkdir(parents=True, exist_ok=True)
    with (args.results / "failures.csv").open("w", newline="") as stream:
        writer=csv.writer(stream, lineterminator="\n")
        writer.writerow(("run","reason"))
        for path in sorted(args.raw.rglob("failure.txt")):
            writer.writerow((str(path.parent.relative_to(args.raw)),path.read_text().strip()))
    if not runs:
        parser.error("no completed exam runs; see failures.csv")
    profiling = [r for r, _ in runs if r["profile_parts"]]
    runs = [(r, p) for r, p in runs if not r["profile_parts"]]
    rows = [row for row, _ in runs]
    def canonical(r):
        return r["variables"] == "characteristic" and not r["alternate"] and (r["kappa"] == (0 if r["scheme"]=="maccormack_k0" else 1)) and r["energy_form"] in ("internal","legacy") and not (r["test"]=="toro2" and r["scheme"]=="maccormack" and r["CFL"]!=.2) and not (
            r["scheme"] == "weno5" and r["test"] == "smooth" and r["dt_mode"] == "cfl")
    def label(r):
        extra = ("/" + r["variables"] if r["variables"] != "characteristic" else "")
        if r["scheme"] == "weno5" and r["test"] == "smooth":
            extra += "/" + r["dt_mode"]
        if r["scheme"].startswith("maccormack"):
            extra += f"/k={r['kappa']}/alt={r['alternate']}"
        if r["scheme"].startswith("cross_"):
            extra += "/" + r["energy_form"]
        if r["scheme"]=="godunov" or (r["test"]=="toro2" and r["scheme"]=="maccormack"):
            extra += f"/C={r['CFL']}"
        return r["scheme"] + "/" + r["flux"] + extra
    args.results.mkdir(parents=True, exist_ok=True)
    compare = args.results / "compare"
    compare.mkdir(exist_ok=True)
    with (args.results / "table.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(r for r in rows if canonical(r))
    write_controls([r for r in rows if canonical(r)],compare/"controls.csv")
    write_conclusions([r for r in rows if canonical(r)],compare/"conclusions.md")

    # Comparison variants have their own table to keep the checker rows unambiguous.
    for scheme in ("eno3", "weno5", "semenov", "maccormack"):
        folder = args.results / "hw" / scheme
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / "variants.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=(*COLUMNS, "variables", "dt_mode", "kappa", "alternate", "passes", "step_s"), extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(r for r in rows if r["scheme"] == scheme or r["scheme"].startswith(scheme+"_") or (scheme=="semenov" and r["test"] in ("recon_sin","adv_step","adv_sin2")))
    if profiling:
        with (compare / "high_order_profile.csv").open("w", newline="") as stream:
            fields = (*COLUMNS, "characteristics_s", "reconstruction_s", "flux_s")
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(profiling)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for test in ("smooth", "sod", "toro3", "adv_step", "adv_sin2"):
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
        ax.set(xlabel="Time, s", ylabel="L1 error")
        ax.legend()
        fig.tight_layout()
        fig.savefig(compare / f"work_precision_{test}.png", dpi=150)
        plt.close(fig)

    # Observed order on every test from neighbouring mesh sizes.
    with (compare / "orders.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("test", "method", "N_coarse", "N_fine", "order"))
        for test, name in sorted({(r["test"], label(r)) for r in rows}):
            selected = sorted((r for r in rows if r["test"] == test and label(r) == name), key=lambda r:r["N"])
            for a, b in zip(selected, selected[1:]):
                if a["N"] != b["N"] and min(a["L1"], b["L1"]) > 0:
                    writer.writerow((test, name, a["N"], b["N"],
                                     math.log(a["Linf" if test=="recon_sin" else "L1"]/b["Linf" if test=="recon_sin" else "L1"])/math.log(b["N"]/a["N"])))
    for test in sorted({r["test"] for r in rows}):
        fig, ax = plt.subplots()
        for name in sorted({label(r) for r in rows if r["test"] == test}):
            selected = sorted((r for r in rows if r["test"] == test and label(r) == name), key=lambda r:r["N"])
            ax.loglog([r["N"] for r in selected], [r["Linf" if test=="recon_sin" else "L1"] for r in selected], "o-", label=name)
        ax.set(xlabel="N", ylabel="Linf error" if test=="recon_sin" else "L1 error")
        ax.legend()
        fig.tight_layout()
        fig.savefig(compare / f"convergence_{test}.png", dpi=150)
        plt.close(fig)

    # §15.10: width in cells between 10% and 90% of the exact density jump.
    # Exact pressure changes at the shock but not at the contact.
    with (compare/"sod_wave_widths.csv").open("w",newline="") as stream:
        writer=csv.writer(stream, lineterminator="\n")
        writer.writerow(("scheme","flux","N","CFL","contact_cells","shock_cells","density_overshoot"))
        for r,p in runs:
            if r["test"]!="sod" or r["scheme"].startswith("cross_"):
                continue
            rho=[float(v["rho"]) for v in p]
            exact=[float(v["rho_exact"]) for v in p]
            pressure=[float(v["p_exact"]) for v in p]
            candidates=range(len(p)//2,len(p)-1)
            shock=max(candidates,key=lambda i:abs(pressure[i+1]-pressure[i]))
            contacts=[i for i in candidates if i<shock and pressure[i]==pressure[i+1]]
            if not contacts:
                continue
            contact=max(contacts,key=lambda i:abs(exact[i+1]-exact[i]))
            if exact[contact]==exact[contact+1]:
                continue
            split=(shock+contact)//2
            def width(i,first,last):
                lo,hi=sorted((exact[i],exact[i+1]))
                a,b=lo+.1*(hi-lo),lo+.9*(hi-lo)
                return sum(a<=v<=b for v in rho[first:last])
            # Restrict the contact to the region after the rarefaction.
            start=contact
            while start>0 and pressure[start-1]==pressure[contact]:
                start-=1
            writer.writerow((r["scheme"],r["flux"],r["N"],r["CFL"],
                width(contact,start,split+1),width(shock,split+1,len(rho)),max(0,max(rho)-max(exact))))
    # All Euler methods together on the required N=200 Sod comparison.
    selected=[(r,p) for r,p in runs if r["test"]=="sod" and r["N"]==200 and canonical(r)
              and r["scheme"] in ("godunov","gk","gkr","semenov","eno3","weno5","maccormack")]
    if selected:
        fig,axes=plt.subplots(3,1,sharex=True,figsize=(8,9))
        x=[float(p["x"]) for p in selected[0][1]]
        for ax,key in zip(axes,("rho","u","p")):
            ax.plot(x,[float(p[key+"_exact"]) for p in selected[0][1]],"k--",label="exact")
            for r,p in selected:
                ax.plot([float(v["x"]) for v in p],[float(v[key]) for v in p],label=r["scheme"])
            ax.set_ylabel(key)
        axes[0].legend(ncol=3); axes[-1].set_xlabel("x"); fig.tight_layout()
        fig.savefig(compare/"sod_N200_all.png",dpi=150)
        plt.close(fig)
    for row, profile in runs:
        test = row["test"]
        group = (args.results / "hw" / row["scheme"] if row["scheme"] in ("eno3", "weno5", "semenov", "maccormack")
                 else args.results / ("toro" if test.startswith("toro") else test))
        if row["scheme"]=="maccormack_k0":
            group=args.results/"hw"/"maccormack"
        group.mkdir(parents=True,exist_ok=True)
        if row["scalar"]:
            if test in ("adv_step","adv_sin2","recon_sin"):
                group=args.results/"hw"/"semenov"
            elif row["scheme"].startswith("maccormack"):
                group=args.results/"hw"/"maccormack"
            group.mkdir(parents=True,exist_ok=True)
            fig, ax=plt.subplots()
            x=[float(p["x"]) for p in profile]
            if test=="recon_sin":
                ax.plot(x,[float(p["error"]) for p in profile],label="reconstruction error")
            else:
                ax.plot(x,[float(p["u"]) for p in profile],label="numerical")
                ax.plot(x,[float(p["u_exact"]) for p in profile],"--",label="exact")
            ax.set_xlabel("x"); ax.legend(); fig.tight_layout()
            fig.savefig(group/f'{test}_{row["scheme"]}_N{row["N"]}.png',dpi=120)
            plt.close(fig)
            continue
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
        fig.savefig(group / f'{test}_{row["scheme"]}_{row["flux"]}_N{row["N"]}_C{row["CFL"]}_{row["variables"]}_{row["dt_mode"]}_k{row["kappa"]}_alt{row["alternate"]}_{row["energy_form"]}.png', dpi=120)
        plt.close(fig)
    # Machine information is recorded on the compute node by the run script.
    if not (compare / "machine.txt").exists():
        print("Warning: machine.txt must describe the compute node, not the plotting node.")
    print(f"Processed {len(rows)} runs")


if __name__ == "__main__":
    main()
