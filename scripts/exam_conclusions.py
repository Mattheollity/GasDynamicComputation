"""Generate measured conclusions for zachet item 6.7 from successful runs."""

SCHEMES = {"godunov", "gk", "gkr", "semenov", "eno3", "weno5", "maccormack"}


def write_conclusions(rows, destination):
    lines = [
        "# Сравнение точности и времени (п. 6.7)",
        "",
        "Числа ниже получены из завершённых расчётов текущей серии. "
        "Сравнивается измеренное время цикла без вывода, один поток. "
        "Целевые ошибки выбраны для иллюстрации; это не дополнительные допуски зачёта.",
        "",
        "| Задача | Цель L1 | Быстрейшая из измеренных конфигураций | N | L1 | Время, с |",
        "|---|---:|---|---:|---:|---:|",
    ]
    for test, targets in (("smooth", (1e-4, 1e-5)), ("sod", (.01, .005))):
        for target in targets:
            eligible = [r for r in rows if r["test"] == test
                        and r["scheme"] in SCHEMES and r["L1"] <= target
                        and r["cpu_s"] > 0]
            if not eligible:
                lines.append(f"| {test} | {target:g} | Нет измеренного результата | — | — | — |")
                continue
            best = min(eligible, key=lambda r: r["cpu_s"])
            lines.append(f"| {test} | {target:g} | {best['scheme']}/{best['flux']} | "
                         f"{best['N']} | {best['L1']:.6g} | {best['cpu_s']:.6g} |")
    lines += [
        "",
        "На гладком решении ENO-3 и WENO-5 дают высокие пространственные порядки; "
        "для WENO-5 используется dt ~ dx^(5/3), чтобы не скрыть пятый порядок временем RK3.",
        "На разрывном решении погрешность определяется главным образом шириной ударных "
        "и контактных волн; повышение формального порядка не гарантирует пропорционального "
        "выигрыша во времени. Сравнение ограничено измеренными сетками, без экстраполяции.",
        "",
        "См. work_precision_smooth.png, work_precision_sod.png, orders.csv и "
        "sod_wave_widths.csv. Отказы сохранены в ../failures.csv. "
        "Роу с защитой HLL и стартовые CFL описаны в docs/EXAM_FIXES.md.",
    ]
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")
