"""A small integration test for the exam input and result contract."""
import json
import csv
from pathlib import Path
import subprocess
import sys
import tempfile


def run(binary, command, path):
    return subprocess.run([binary, command, "--input", str(path)],
                          capture_output=True, text=True)


def conserved(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    totals = [0.0, 0.0, 0.0]
    for row in rows:
        rho, u, p = (float(row[key]) for key in ("rho", "u", "p"))
        for j, value in enumerate((rho, rho * u, p / .4 + .5 * rho * u * u)):
            totals[j] += value / len(rows)
    return totals


def lagrangian_totals(directory, suffix):
    with (directory / f"profile_{suffix}.csv").open() as stream:
        cells = list(csv.DictReader(stream))
    with (directory / f"nodes_{suffix}.csv").open() as stream:
        nodes = list(csv.DictReader(stream))
    mass = energy = 0.0
    for i, cell in enumerate(cells):
        width = float(nodes[i+1]["x"]) - float(nodes[i]["x"])
        cell_mass = width * float(cell["rho"])
        # §13.8: kinetic energy uses the two nodal half-masses.
        kinetic = (float(nodes[i]["u"])**2 + float(nodes[i+1]["u"])**2) / 4
        mass += cell_mass
        energy += cell_mass * (float(cell["e"]) + kinetic)
    return mass, energy


def main():
    binary, source = sys.argv[1:]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        input_file = root / "case.ini"
        base = (Path(source) / "smooth.ini").read_text().replace(
            "output_dir = results/raw/smooth", f"output_dir = {root / 'out'}")
        base = base.replace("N = 200", "N = 20").replace("t_end = 1", "t_end = 0.1")
        input_file.write_text(base.replace("N = 20", "N = -1"))
        bad = run(binary, "validate", input_file)
        assert bad.returncode and ": N:" in bad.stderr and "case.ini:" in bad.stderr, bad.stderr
        input_file.write_text(base + "unexpected = 1\n")
        bad = run(binary, "validate", input_file)
        assert bad.returncode and ": unexpected:" in bad.stderr, bad.stderr
        input_file.write_text(base + "startup_cfl = 0.2\n")
        bad = run(binary, "validate", input_file)
        assert bad.returncode and "startup_steps" in bad.stderr, bad.stderr
        input_file.write_text(base + "startup_cfl = 0.9\nstartup_steps = 5\n")
        bad = run(binary, "validate", input_file)
        assert bad.returncode and "startup_cfl" in bad.stderr, bad.stderr
        input_file.write_text(base)
        good = run(binary, "run", input_file)
        assert good.returncode == 0, good.stderr
        output = root / "out"
        assert not (output / "checkpoints").exists()
        assert (output / "input.ini").read_text() == base
        assert (output / "run_info.txt").exists()
        # CHECK: TEST_CONSERVATION
        initial = conserved(output / "profile_t_0.00000000.csv")
        final = conserved(output / "profile_final.csv")
        assert max(abs(a - b) for a, b in zip(initial, final)) < 1e-12
        # The exam Toro numbering differs from the original practice numbering.
        for test in ("toro1", "toro2", "toro3", "toro4", "toro5"):
            assert run(binary, "validate", Path(source) / f"{test}.ini").returncode == 0
        cfg = json.loads((output / "effective_config.json").read_text())
        assert cfg["case"] == "smooth"

        # Closed Lagrangian domain: weighted energy form §13.8.
        cross = (Path(source) / "sod.ini").read_text()
        fields = {"scheme": "cross_q12", "flux": "none", "N": 200, "cfl": .3,
                  "bc_left": "reflective", "bc_right": "reflective",
                  "output_dir": root / "cross"}
        input_file.write_text("\n".join(
            f"{key} = {fields[key]}" if key in fields else line
            for line in cross.splitlines() for key in [line.split("=", 1)[0].strip()]
        ) + "\nenergy_form = weighted\n")
        good = run(binary, "run", input_file)
        assert good.returncode == 0, good.stderr
        initial = lagrangian_totals(root / "cross", "t_0.00000000")
        final = lagrangian_totals(root / "cross", "final")
        assert max(abs(a - b) for a, b in zip(initial, final)) < 1e-12


if __name__ == "__main__":
    main()
