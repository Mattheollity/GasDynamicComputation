import argparse
import csv
import itertools
import json
import os
import pathlib
import subprocess
import sys

SCHEMES = ("godunov", "gk", "gkr")
TORO = tuple(f"toro{number}" for number in range(1, 6))
CFL = (0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1)


def jobs(study, quick, schemes=SCHEMES):
    if study == "profiles":
        return [(case, scheme, 200, 0.45) for case, scheme in itertools.product(TORO, schemes)]
    if study == "cfl":
        grids = (200, 400, 800) if not quick else (100, 200)
        return list(itertools.product(TORO, schemes, grids, CFL if not quick else (0.3, 0.45, 0.9, 1.1)))
    if study == "order":
        grids = (100, 200, 400, 800, 1600) if not quick else (100, 200, 400)
        result = []
        for case, scheme, cells in itertools.product(TORO, schemes, grids):
            for cfl in ((0.3, 0.45) if scheme == "gk" else (0.45, 0.9)):
                result.append((case, scheme, cells, cfl))
        return result
    if study == "smooth":
        grids = (25, 50, 100, 200, 400, 800, 1600) if not quick else (25, 50, 100, 200)
        return list(itertools.product(("smooth",), schemes, grids, (0.3, 0.5, 0.9)))
    if study == "benchmark":
        grids = (100, 200, 400, 800, 1600, 3200) if not quick else (100, 200, 400)
        result = []
        for case, scheme, cells in itertools.product(("toro1", "smooth"), schemes, grids):
            result.append((case, scheme, cells, 0.45 if scheme == "gk" else 0.9))
        return result
    raise ValueError("unknown study")


def task_path(root, study, case, scheme, cells, cfl):
    return root / study / case / scheme / f"n{cells}_cfl{cfl:.2f}"


def execute(args):
    schemes = ("vnr",) if args.scheme == "vnr" else SCHEMES
    all_jobs = jobs(args.study, args.quick, schemes)
    selected = []
    for index, (case, scheme, cells, cfl) in enumerate(all_jobs):
        if index % args.tasks != args.task_index:
            continue
        if args.case and case != args.case:
            continue
        if args.scheme and scheme != args.scheme:
            continue
        selected.append((case, scheme, cells, cfl))
    failed = 0
    for number, (case, scheme, cells, cfl) in enumerate(selected, 1):
        directory = task_path(args.output, args.study, case, scheme, cells, cfl)
        metrics = directory / "metrics.json"
        if args.resume and metrics.is_file():
            print(f"SKIP {case} {scheme} {cells} {cfl}", flush=True)
            continue
        command = [str(args.binary), "run", "--case", case, "--scheme", scheme,
                   "--cells", str(cells), "--cfl", str(cfl), "--threads", str(args.threads),
                   "--output", str(directory)]
        print(f"[{number}/{len(selected)}] {case} {scheme} N={cells} CFL={cfl}", flush=True)
        result = subprocess.run(command, text=True, capture_output=True)
        if result.returncode:
            failed += 1
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "failure.txt").write_text(result.stdout + result.stderr, encoding="utf-8")
            print(f"FAIL {case} {scheme} N={cells} CFL={cfl}: {result.stderr.strip()}", flush=True)
        else:
            print(result.stdout.strip(), flush=True)
    print(f"Completed {len(selected)} jobs, failed {failed}")
    return int(failed > 0)


def summarize(root):
    rows = []
    columns = ("study", "case", "scheme", "cells", "cfl", "time", "steps", "fallbacks",
               "l1_density", "tv_excess", "tv_exact", "mass", "momentum", "energy",
               "compute_seconds", "wall_seconds", "status")
    for file in sorted(root.glob("*/*/*/*/metrics.json")):
        data = json.loads(file.read_text(encoding="utf-8"))
        rows.append({**data, "study": file.parents[3].name, "status": "ok"})
    for file in sorted(root.glob("*/*/*/*/failure.txt")):
        relative = file.relative_to(root).parts
        label = relative[3]
        cells, cfl = label.split("_cfl")
        rows.append({"study": relative[0], "case": relative[1], "scheme": relative[2],
                     "cells": cells.removeprefix("n"), "cfl": cfl, "status": "failed"})
    root.mkdir(parents=True, exist_ok=True)
    with (root / "results.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved {len(rows)} results to {root / 'results.csv'}")


def main():
    parser = argparse.ArgumentParser(description="CFDToolkit cluster-friendly benchmark runner")
    parser.add_argument("study", choices=("profiles", "cfl", "order", "smooth", "benchmark", "summarize", "count"))
    parser.add_argument("--binary", type=pathlib.Path, default=pathlib.Path("build/cfdtoolkit"))
    parser.add_argument("--output", type=pathlib.Path, default=pathlib.Path("study_results"))
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--case")
    parser.add_argument("--scheme", choices=(*SCHEMES, "vnr"))
    parser.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
    parser.add_argument("--tasks", type=int, default=int(os.environ.get("CFD_TASK_COUNT", "1")))
    parser.add_argument("--task-index", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", "0")))
    args = parser.parse_args()
    if args.study == "summarize":
        summarize(args.output)
        return 0
    if args.study == "count":
        for study in ("profiles", "cfl", "order", "smooth", "benchmark"):
            print(study, len(jobs(study, args.quick, ("vnr",) if args.scheme == "vnr" else SCHEMES)))
        return 0
    if args.tasks <= 0 or args.task_index < 0 or args.task_index >= args.tasks:
        parser.error("task-index must be in [0, tasks)")
    return execute(args)


if __name__ == "__main__":
    sys.exit(main())
