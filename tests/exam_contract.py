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


if __name__ == "__main__":
    main()
