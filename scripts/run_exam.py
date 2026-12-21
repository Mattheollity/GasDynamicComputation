"""Exam calculation series: baseline Euler methods plus ENO-3 and WENO-5."""
import argparse
import itertools
from pathlib import Path
import subprocess

HIGH = ("eno3", "weno5")


def jobs(quick, high_only):
    schemes = HIGH if high_only else ("godunov", "gk", "gkr", *HIGH)
    tests = ["smooth", "sod"] if quick else ["smooth", "sod", *(f"toro{i}" for i in range(1, 6))]
    for test, scheme in itertools.product(tests, schemes):
        high = scheme in HIGH
        cells = [20] if quick else ([20, 40, 80, 160, 320] if test == "smooth"
                else [50, 100, 200, 400, 800] if test == "sod" or high else [100, 200])
        cfl = {"godunov": .9, "gk": .4, "gkr": .8, "eno3": .4, "weno5": .4}[scheme]
        if test == "smooth":
            cfl = .4
        if test == "toro2" and scheme == "weno5":
            cfl = .2
        for n in cells:
            yield test, scheme, n, cfl, {}
            if scheme == "weno5" and test == "smooth":
                yield test, scheme, n, cfl, {"dt_mode": "cfl"}
            if high and test in ("toro3", "toro4") and n in (100, 200):
                yield test, scheme, n, cfl, {"variables": "conservative"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("build/cfdtoolkit"))
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--high-order-only", action="store_true")
    parser.add_argument("--profile", action="store_true", help="separate profiling runs, excluded from comparison")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = args.binary.resolve()
    raw = root / "results/raw"
    for test, scheme, n, cfl, options in jobs(args.quick, args.high_order_only):
        tag = "_".join(options.values())
        case = raw / test / scheme / (f"N{n}_{tag}" if tag else f"N{n}")
        if args.profile:
            if scheme not in HIGH or n != (160 if test == "smooth" else 200 if test == "sod" else 100) or options:
                continue
            case = case / "timing"
            options = {"profile_parts": "true"}
        case.mkdir(parents=True, exist_ok=True)
        template = (root / "inputs" / f"{test}.ini").read_text()
        fields = {"scheme": scheme, "N": n, "cfl": cfl, "output_dir": case,
                  "flux": "hllc" if scheme in HIGH else "exact"}
        lines = [f"{key} = {fields[key]}" if key in fields else line
                 for line in template.splitlines()
                 for key in [line.split("=", 1)[0].strip()]]
        lines.extend(f"{k} = {v}" for k, v in options.items())
        input_file = case / "job.ini"
        input_file.write_text("\n".join(lines) + "\n")
        (case / "run_info.txt").unlink(missing_ok=True)
        subprocess.run([str(binary), "run", "--input", str(input_file)], cwd=root, check=True)


if __name__ == "__main__":
    main()
