"""Numerical acceptance checks from zachet.pdf; no solver execution."""
import csv
import math


def write_controls(rows, destination):
    checks = []

    def select(scheme, test, n):
        return next((r for r in rows if r["scheme"] == scheme and r["test"] == test and r["N"] == n), None)

    def record(name, value, relation, threshold):
        passed = value is not None and (value <= threshold if relation == "<=" else value >= threshold)
        checks.append((name, "" if value is None else value, relation, threshold,
                       "missing" if value is None else "pass" if passed else "fail"))

    def bound(scheme, test, n, column, threshold, relation="<="):
        row = select(scheme, test, n)
        record(f"{scheme}/{test}/N={n}/{column}", float(row[column])
               if row and row[column] != "" else None, relation, threshold)

    def order(scheme, test, threshold, n1=80, n2=160):
        a, b = select(scheme, test, n1), select(scheme, test, n2)
        value = math.log2(a["L1"]/b["L1"]) if a and b and min(a["L1"],b["L1"])>0 else None
        record(f"{scheme}/{test}/order {n1}-{n2}", value, ">=", threshold)

    for scheme, threshold in (("upwind",.85),("lax_friedrichs",.85),
                              ("lax_wendroff",1.85),("beam_warming",1.85)):
        order(scheme,"lin_sine",threshold,160,320)
    for scheme in ("tvd_minmod","tvd_vanleer","tvd_superbee","tvd_mc","semenov_sim"):
        bound(scheme,"adv_step",100,"TV_growth",1e-10)
    bound("lax_wendroff","adv_step",100,"TV_growth",.001,">=")
    for scheme, threshold in (("godunov",.85),("gkr",1.8),("eno3",2.7),("weno5",4.5),("maccormack",1.8)):
        order(scheme,"smooth",threshold)
    for scheme, limits, smooth in (("eno3",(.0086,.018,.16,.5,.06),1e-5),
                                   ("weno5",(.0074,.015,.14,.42,.048),5e-8)):
        bound(scheme,"smooth",160,"L1",smooth)
        for i, limit in enumerate(limits,1):
            bound(scheme,f"toro{i}",100,"L1",limit)
    bound("semenov_sim","recon_sin",256,"Linf",7.5e-5)
    for scheme, step, sine in (("semenov_mm",.064,.009),("semenov_sim",.047,.0057)):
        bound(scheme,"adv_step",100,"L1",step)
        bound(scheme,"adv_sin2",100,"L1",sine)
    order("maccormack","lin_sine",1.9,160,320)
    order("maccormack","hopf",1.85,160,320)
    bound("maccormack","lin_sine",160,"L1",5.6e-4)
    for test, limit in (("sod",.0065),("toro1",.0081),("toro3",.21),("toro4",.6)):
        bound("maccormack",test,200,"L1",limit)
    bound("maccormack_k0","sod",200,"L1",.02,">=")
    with destination.open("w",newline="") as stream:
        writer=csv.writer(stream, lineterminator="\n")
        writer.writerow(("check","value","relation","limit","status"))
        writer.writerows(checks)
