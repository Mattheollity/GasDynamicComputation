"""Check the exact thresholds from hwlast.pdf on smooth and Toro problems."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def calculate(binary, source, root, method, test, n, cfl):
    directory = root / f"{method}_{test}_{n}"
    directory.mkdir()
    fields = {"scheme": method, "flux": "hllc", "N": n, "cfl": cfl, "output_dir": directory}
    lines = (source / f"{test}.ini").read_text().splitlines()
    path = directory / "job.ini"
    path.write_text("\n".join(f"{key} = {fields[key]}" if key in fields else line
                              for line in lines for key in [line.split("=")[0].strip()]))
    subprocess.run([binary, "run", "--input", str(path)], check=True)
    with (directory / "profile_final.csv").open() as stream:
        return sum(abs(float(r["rho"]) - float(r["rho_exact_average"])) for r in csv.DictReader(stream))/n


def main():
    binary, source = sys.argv[1:]
    with tempfile.TemporaryDirectory() as tmp:
        for method, limits, order, bound in (
                ("eno3", (.0086,.018,.16,.5,.06), 2.7, 1e-5),
                ("weno5", (.0074,.015,.14,.42,.048), 4.5, 5e-8)):
            run = lambda test, n, c: calculate(binary, Path(source), Path(tmp), method, test, n, c)
            coarse, fine = run("smooth",80,.4), run("smooth",160,.4)
            assert fine <= bound and math.log2(coarse/fine) >= order, (method, coarse, fine)
            for i, limit in enumerate(limits, 1):
                error = run(f"toro{i}",100,.2 if method=="weno5" and i==2 else .4)
                assert error <= limit, (method, i, error, limit)


if __name__ == "__main__":
    main()
