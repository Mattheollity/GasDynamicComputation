import argparse
import csv
import math
import pathlib
from collections import defaultdict


def analyze(rows):
    lines = ["# CFDToolkit: сводный анализ", ""]
    groups = defaultdict(list)
    for row in rows:
        if row.get("status") == "ok":
            groups[(row["study"], row["case"], row["scheme"], row["cfl"])].append(row)
    lines += ["## Сходимость на гладкой волне", "", "| Схема | CFL | N → 2N | L1(N) | L1(2N) | Порядок |",
              "|---|---:|---|---:|---:|---:|"]
    for (study, case, scheme, cfl), samples in sorted(groups.items()):
        if study != "smooth":
            continue
        ordered = sorted(samples, key=lambda sample: int(sample["cells"]))
        for first, second in zip(ordered, ordered[1:]):
            n = int(first["cells"])
            if int(second["cells"]) != 2 * n:
                continue
            coarse = float(first["l1_density"])
            fine = float(second["l1_density"])
            order = math.log2(coarse / fine) if coarse > 0 and fine > 0 else float("nan")
            lines.append(f"| {scheme} | {cfl} | {n} → {2*n} | {coarse:.6g} | {fine:.6g} | {order:.3f} |")
    lines += ["", "## Перебор CFL", "",
              "Показано **наибольшее прошедшее значение среди фактически рассчитанных**, а не универсальная граница устойчивости.", "",
              "Критерий: положительное состояние и TV+ <= 0.02 * TV_exact, только тесты 1–4.", "",
              "| Тест | Схема | N | Проверено CFL | CFLmax по критерию |",
              "|---|---|---:|---|---:|"]
    cflgroups = defaultdict(list)
    for row in rows:
        if row.get("study") == "cfl" and row.get("case") != "toro5":
            cflgroups[(row["case"], row["scheme"], row["cells"])].append(row)
    for (case, scheme, cells), samples in sorted(cflgroups.items()):
        valid = [float(row["cfl"]) for row in samples if row.get("status") == "ok"
                 and float(row.get("tv_excess") or 0) <= 0.02 * float(row.get("tv_exact") or 0)]
        shown = ", ".join(sorted({row["cfl"] for row in samples}, key=float))
        lines.append(f"| {case} | {scheme} | {cells} | {shown} | {max(valid) if valid else 'нет'} |")
    lines += ["", "## Примечания", "",
              "Неудачные расчёты можно найти в `results.csv` со статусом `failed` и в `failure.txt`.",
              "Наблюдаемый порядок на разрывах не следует приравнивать к формальному порядку на гладких решениях.",
              "Проводите полную сетку экспериментов перед выводами об утверждениях У1–У5."]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description="Summarize CFL thresholds and convergence orders")
    parser.add_argument("--input", type=pathlib.Path, default=pathlib.Path("study_results/results.csv"))
    parser.add_argument("--output", type=pathlib.Path, default=pathlib.Path("study_results/analysis.md"))
    args = parser.parse_args()
    with args.input.open(newline="", encoding="utf-8") as stream:
        data = list(csv.DictReader(stream))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(analyze(data), encoding="utf-8")
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
