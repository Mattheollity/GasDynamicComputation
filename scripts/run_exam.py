"""Exam calculation series. Failed numerical runs are preserved, not repaired."""
import argparse
import itertools
from pathlib import Path
import subprocess

HIGH = ("eno3", "weno5")
SCALAR = ("upwind", "lax_friedrichs", "lax_wendroff", "beam_warming")
TVD = ("tvd_minmod", "tvd_vanleer", "tvd_superbee", "tvd_mc")
LIMIT = ("lin_godunov", "lin_minmod", "semenov_s0", "semenov_mm",
         "semenov_sim", "lin_vanleer", "semenov_vl")
GAS = ("godunov", "gk", "gkr", "semenov", *HIGH, "maccormack", "maccormack_k0")


def jobs(quick, high_only):
    schemes = HIGH if high_only else GAS
    tests = ["smooth", "sod"] if quick else ["smooth", "sod", *(f"toro{i}" for i in range(1, 6))]
    for test, scheme in itertools.product(tests, schemes):
        high = scheme in HIGH
        cells = [20] if quick else ([20, 40, 80, 160, 320] if test == "smooth"
                else [50, 100, 200, 400, 800] if test == "sod" or high else [100, 200])
        cfl = {"godunov": .9, "gk": .4, "gkr": .8, "semenov": .4,
               "eno3": .4, "weno5": .4, "maccormack": .8, "maccormack_k0": .8}[scheme]
        if test == "smooth":
            cfl = .4
        if test == "toro2" and scheme == "weno5":
            cfl = .2  # prescribed smaller CFL, not a retry or correction
        if scheme.startswith("maccormack"):
            if test == "toro2":
                cfl = .2
            elif test == "toro3":
                cfl = .4
        flux = "hllc" if high else "none" if scheme.startswith("maccormack") else "exact"
        for n in cells:
            # §23.17 uses C=.2 on Toro 2. A short smaller startup step
            # prevents the initial predictor from leaving the admissible set.
            options = {"startup_cfl": .05, "startup_steps": 5} if (
                test == "toro2" and scheme == "maccormack") else {}
            yield test, scheme, flux, n, cfl, options
            if scheme == "weno5" and test == "smooth":
                yield test, scheme, flux, n, cfl, {"dt_mode": "cfl"}
            if high and test in ("toro3", "toro4") and n in (100, 200):
                yield test, scheme, flux, n, cfl, {"variables": "conservative"}
            if test == "sod" and scheme == "maccormack" and n == 200:
                for kappa in (".5", "2"):
                    yield test, scheme, flux, n, cfl, {"kappa": kappa}
            if test == "sod" and scheme == "maccormack_k0" and n == 200:
                yield test, scheme, flux, n, cfl, {"alternate": "true"}
            if test == "toro2" and scheme == "maccormack" and n == 200:
                for courant in (.1, .3, .4, .5, .6, .7, .8):
                    yield test, scheme, flux, n, courant, {}
    if high_only:
        return
    for test in tests:
        if test == "smooth":
            continue
        for flux in ("exact", "roe", "roe_nofix", "osher", "hll", "hllc"):
            # §17.12 and §18: use the same startup for every Riemann flux.
            yield test, "godunov", flux, 100, .8, {"startup_cfl": .2, "startup_steps": 5}
        if test == "toro2":
            yield test, "godunov", "roe_raw", 100, .8, {"startup_cfl": .2, "startup_steps": 5}
    for test in ("sod", "toro3"):
        for scheme in ("cross_q0", "cross_q1", "cross_q2", "cross_q12"):
            for form in ("internal", "divergence", "weighted"):
                options = {} if form == "internal" else {"energy_form": form}
                yield test, scheme, "none", 200, .3, options
    for scheme in (*SCALAR, *TVD, "maccormack"):
        for n in ([20] if quick else [20, 40, 80, 160, 320]):
            yield "lin_sine", scheme, "none", n, .8 if scheme=="maccormack" else .5, {}
    for n in ([20] if quick else [20, 40, 80, 160, 320]):
        yield "hopf", "maccormack", "none", n, .8, {}
    for test in ("adv_step",):
        for scheme in (*SCALAR, *TVD, *LIMIT):
            for n in ([100] if quick else [100, 400]):
                yield test, scheme, "none", n, .5, {}
    for scheme in (*LIMIT, "lin_third"):
        for n in ([32] if quick else [32, 64, 128, 256]):
            yield "recon_sin", scheme, "none", n, .5, {}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("build/cfdtoolkit"))
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--high-order-only", action="store_true")
    parser.add_argument("--profile", action="store_true", help="separate profiling runs")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = args.binary.resolve()
    raw = root / "results/raw"
    for test, scheme, flux, n, cfl, options in jobs(args.quick, args.high_order_only):
        # The startup schedule is part of the canonical configuration,
        # not a second result row. Replace previous canonical outputs.
        tag = "_".join(f"{key}{value}" for key, value in options.items()
                       if key not in ("startup_cfl", "startup_steps"))
        case = raw / test / scheme / f"{flux}_N{n}_C{cfl}{'_'+tag if tag else ''}"
        if args.profile:
            if scheme not in HIGH or n != (160 if test == "smooth" else 200 if test == "sod" else 100) or options:
                continue
            case = case / "timing"
            options = {"profile_parts": "true"}
        case.mkdir(parents=True, exist_ok=True)
        template = (root / "inputs" / f"{test}.ini").read_text()
        fields = {"scheme": scheme, "N": n, "cfl": cfl, "output_dir": case, "flux": flux}
        lines = [f"{key} = {fields[key]}" if key in fields else line
                 for line in template.splitlines()
                 for key in [line.split("=", 1)[0].strip()]]
        lines.extend(f"{k} = {v}" for k, v in options.items())
        input_file = case / "job.ini"
        input_file.write_text("\n".join(lines) + "\n")
        for name in ("run_info.txt", "failure.txt", "profile_final.csv"):
            (case / name).unlink(missing_ok=True)
        completed = subprocess.run([str(binary), "run", "--input", str(input_file)],
                                   cwd=root, capture_output=True, text=True)
        if completed.returncode:
            (case / "failure.txt").write_text(completed.stderr or completed.stdout)
            print(f"FAILED {case.relative_to(raw)}: {completed.stderr.strip()}", flush=True)
        else:
            print(f"OK {case.relative_to(raw)}", flush=True)


if __name__ == "__main__":
    main()
