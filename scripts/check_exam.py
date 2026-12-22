"""Local structural/numerical checklist for the mandatory exam rows.

This is not the teacher's external checker; it never edits result rows.
"""
import csv
import math
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
GAS = ("godunov", "gk", "gkr", "semenov", "eno3", "weno5", "maccormack")
TORO = tuple(f"toro{i}" for i in range(1, 6))


def main():
    with (ROOT / "results/table.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    with (ROOT / "results/compare/controls.csv").open() as stream:
        controls = list(csv.DictReader(stream))
    errors = []

    def require(condition, explanation):
        if not condition:
            errors.append(explanation)

    def has(test, scheme, n, flux=None):
        return any(r["test"] == test and r["scheme"] == scheme
                   and int(r["N"]) == n and (flux is None or r["flux"] == flux)
                   for r in rows)

    for scheme in ("upwind", "lax_friedrichs", "lax_wendroff", "beam_warming"):
        require(has("lin_sine", scheme, 160), f"2.1: {scheme}")
    for scheme in ("tvd_minmod", "tvd_vanleer", "tvd_superbee", "tvd_mc"):
        require(has("adv_step", scheme, 100), f"2.2: {scheme}")
    for scheme in ("cross_q0", "cross_q1", "cross_q2", "cross_q12"):
        require(has("sod", scheme, 200), f"3.4: Sod {scheme}")
    for scheme in ("cross_q2", "cross_q12"):
        require(has("toro3", scheme, 200), f"3.4: Toro 3 {scheme}")
    for test in ("sod", *TORO):
        for flux in ("exact", "roe", "osher", "hll", "hllc"):
            require(has(test, "godunov", 100, flux), f"4.7: {test}/{flux}")
    for scheme in GAS:
        require(has("smooth", scheme, 160), f"6.1: {scheme}")
        for n in (50, 100, 200, 400, 800):
            require(has("sod", scheme, n), f"6.2/6.4: Sod {scheme} N={n}")
        for test in TORO:
            for n in (100, 200):
                require(has(test, scheme, n), f"6.3: {test}/{scheme} N={n}")
    for row in rows:
        try:
            valid = all(math.isfinite(float(row[k])) and float(row[k]) >= 0
                        for k in ("L1", "Linf")) and math.isfinite(float(row["cpu_s"])) and float(row["cpu_s"]) > 0
        except (ValueError, KeyError):
            valid = False
        require(valid, f"invalid metrics: {row}")
    for control in controls:
        require(control["status"] == "pass", f"{control['check']}: {control['status']}")
    require(len(controls) == 40, "expected 40 numerical tolerance checks")
    for path in ("README.md", "CMakeLists.txt", "results/compare/machine.txt",
                 "results/compare/conclusions.md", "results/compare/sod_N200_all.png",
                 "results/compare/work_precision_smooth.png", "results/compare/work_precision_sod.png",
                 "hw/eno3.pdf", "hw/weno5.pdf", "hw/semenov.pdf", "hw/maccormack.pdf"):
        require((ROOT / path).is_file() and (ROOT / path).stat().st_size > 0, f"missing file: {path}")
    markers = set("INPUT_PARSE TEST_CONSERVATION LIN_UPWIND LIN_LF LIN_LW LIN_BW TVD_LIMITER "
                  "CROSS_STEP ART_VISC CROSS_ENERGY RIEMANN_EXACT RIEMANN_ROE ENTROPY_FIX "
                  "RIEMANN_OSHER RIEMANN_HLL RIEMANN_HLLC RIEMANN_FACTORY GODUNOV_STEP "
                  "KOLGAN_RECON GKR_PREDICTOR SEMENOV_LIMIT ENO3_RECON WENO5_WEIGHTS "
                  "RK3_SSP CHAR_VARS MACCORMACK_STEP MACCORMACK_VISC CFL_DT BOUNDARY".split())
    locations = {}
    for folder in ("src", "tests"):
        for path in sorted((ROOT / folder).rglob("*")):
            if path.suffix not in (".cpp", ".hpp", ".py"):
                continue
            for number, line in enumerate(path.read_text().splitlines(), 1):
                match = re.search(r"(?:#|//) CHECK: ([A-Z0-9_]+)", line)
                if match:
                    locations.setdefault(match[1], []).append(f"{path.relative_to(ROOT)}:{number}")
    for marker in sorted(markers):
        require(len(locations.get(marker, [])) == 1, f"missing/duplicate marker: {marker}")
    print(f"Numerical tolerances: {sum(c['status']=='pass' for c in controls)}/{len(controls)}")
    print(f"Completed result rows: {len(rows)}")
    print(f"Mandatory markers: {len(markers & locations.keys())}/{len(markers)}")
    for marker in sorted(markers):
        print(marker, ", ".join(locations.get(marker, [])))
    for error in errors:
        print("FAIL:", error)
    print("Manual checks: actual cluster execution, individual lecture notes, authorship, oral defense.")
    print("Local result:", "PASS" if not errors else "FAIL")
    return int(bool(errors))


if __name__ == "__main__":
    sys.exit(main())
