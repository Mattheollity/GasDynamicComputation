"""Run currently available Euler schemes on the exam model problems."""
import argparse
import itertools
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("build/cfdtoolkit"))
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = args.binary.resolve()
    raw = root / "results/raw"
    tests = ["smooth", "sod"] if args.quick else ["smooth", "sod", *(f"toro{i}" for i in range(1, 6))]
    for test, scheme in itertools.product(tests, ("godunov", "gk", "gkr")):
        cells = [20] if args.quick else ([20, 40, 80, 160, 320] if test == "smooth"
                else [50, 100, 200, 400, 800] if test == "sod" else [100, 200])
        cfl = {"godunov": .9, "gk": .4, "gkr": .8}[scheme] if test != "smooth" else .4
        template = (root / "inputs" / f"{test}.ini").read_text()
        for n in cells:
            case = raw / test / scheme / f"N{n}"
            case.mkdir(parents=True, exist_ok=True)
            fields = {"scheme": scheme, "N": n, "cfl": cfl, "output_dir": case}
            lines = [f"{key} = {fields[key]}" if key in fields else line
                     for line in template.splitlines()
                     for key in [line.split("=", 1)[0].strip()]]
            input_file = case / "job.ini"
            input_file.write_text("\n".join(lines) + "\n")
            (case / "run_info.txt").unlink(missing_ok=True)
            subprocess.run([str(binary), "run", "--input", str(input_file)], cwd=root, check=True)


if __name__ == "__main__":
    main()
