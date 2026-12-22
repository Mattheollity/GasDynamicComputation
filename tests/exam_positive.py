"""Regression: the lecture (22.7) must preserve positive gas states in Toro 2."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile


def run_case(binary, inputs, test, scheme, flux, cells, cfl, **options):
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        out = root / "out"
        fields = dict(scheme=scheme, flux=flux, N=cells, cfl=cfl, output_dir=out)
        lines = []
        for line in (inputs / f"{test}.ini").read_text().splitlines():
            key = line.split("=", 1)[0].strip()
            lines.append(f"{key} = {fields[key]}" if key in fields else line)
        lines.extend(f"{key} = {value}" for key, value in options.items())
        config = root / "case.ini"
        config.write_text("\n".join(lines) + "\n")
        completed = subprocess.run([binary, "run", "--input", str(config)],
                                   capture_output=True, text=True, timeout=60)
        assert completed.returncode == 0, completed.stderr
        with (out / "profile_final.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == cells
        assert all(float(row["rho"]) > 0 and float(row["p"]) > 0 for row in rows)
        error = sum(abs(float(row["rho"]) - float(row["rho_exact_average"]))
                    for row in rows) / cells
        info = dict(line.split("=", 1) for line in
                    (out / "run_info.txt").read_text().splitlines())
        return error, info


def main():
    binary, source = sys.argv[1:]
    inputs = Path(source)
    for scheme, cfl, limit in (("eno3", .4, .018), ("weno5", .2, .015)):
        error, _ = run_case(binary, inputs, "toro2", scheme, "hllc", 100, cfl)
        assert error <= limit, (scheme, error, limit)
    _, info = run_case(binary, inputs, "toro2", "godunov", "roe", 100, .8,
                       startup_cfl=.2, startup_steps=5)
    assert int(info["roe_hll_fallbacks"]) > 0
    run_case(binary, inputs, "toro3", "godunov", "osher", 100, .8,
             startup_cfl=.2, startup_steps=5)
    for cells in (100, 200):
        error, _ = run_case(binary, inputs, "toro2", "maccormack", "none", cells, .2,
                            startup_cfl=.05, startup_steps=5)
        assert error < .018 if cells == 100 else error < .012


if __name__ == "__main__":
    main()
