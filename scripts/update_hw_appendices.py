"""Generate current-results appendices for the supplied historical reports.

Run after postprocess.py. The main TeX report preserves the previous run;
the first page presents the new data and clearly labels the historical part.
"""
import csv
import io
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import fitz
from pypdf import PdfReader, PdfWriter
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate, Paragraph, Table, TableStyle, Image, Spacer

ROOT = Path(__file__).resolve().parents[1]
HW = ROOT / "hw"
RESULTS = ROOT / "results"
SCHEMES = ("eno3", "weno5", "maccormack", "semenov")
LABELS = {
    "eno3": "ENO-3",
    "weno5": "WENO-5",
    "maccormack": "Мак-Кормак",
    "semenov": "Семёнов",
}
NOTES = {
    "eno3": r"Восстановлена поправка (22.7): обе грани ячейки приближаются к её среднему одним коэффициентом $\theta$. "
            r"При $C=0.4$ все пять сеток Торо 2 завершились; контроль $L_1(N=100)\leq0.018$ выполнен.",
    "weno5": r"Восстановлена поправка (22.7) и сохранён уменьшенный шаг $C=0.2$ на Торо 2. "
             r"Все пять сеток завершились; контроль $L_1(N=100)\leq0.015$ выполнен.",
    "maccormack": r"Формулы (23.11), (23.17)--(23.18) не изменены. "
                  r"Для Торо 2 первые пять шагов имеют $C=0.05$, затем $C=0.2$ (§23.17). "
                  r"Постоянный $C=0.2$ в исходной серии приводил к отказу; это явно отличается от опубликованного постоянного шага.",
    "semenov": r"Алгоритм §15б не изменялся. Повторная серия подтверждает допуски реконструкции, переноса и полной вариации.",
}


def create_pdf(scheme, rows, passed, total):
    """Prepend one clearly labelled current-results page to the archived PDF."""
    font_dir = Path("/usr/share/fonts/truetype/dejavu")
    pdfmetrics.registerFont(TTFont("ExamBody", str(font_dir / "DejaVuSans.ttf")))
    pdfmetrics.registerFont(TTFont("ExamBold", str(font_dir / "DejaVuSans-Bold.ttf")))
    title = ParagraphStyle("title", fontName="ExamBold", fontSize=17, leading=23, spaceAfter=12)
    body = ParagraphStyle("body", fontName="ExamBody", fontSize=10.5, leading=15, spaceAfter=9)
    bold = ParagraphStyle("bold", parent=body, fontName="ExamBold")
    explanations = {
        "eno3": "Восстановлена поправка (22.7): обе грани приближаются к среднему ячейки "
                "одним коэффициентом θ. C=0,4; допуск L1 при N=100: 0,018.",
        "weno5": "Восстановлена поправка (22.7), сохранён уменьшенный шаг C=0,2. "
                 "Допуск L1 при N=100: 0,015.",
        "maccormack": "Формулы (23.11), (23.17)–(23.18) сохранены. На Торо 2 C=0,05 первые "
                       "пять шагов, затем C=0,2; отличие от постоянного C=0,2 в лекции указано явно.",
        "semenov": "Алгоритм §15б не изменялся. Повторная серия подтверждает допуски "
                   "реконструкции, переноса и полной вариации.",
    }
    buffer = io.BytesIO()
    doc = SimpleDocTemplate(buffer, pagesize=A4, leftMargin=45, rightMargin=45,
                            topMargin=40, bottomMargin=40)
    story = [
        Paragraph("Актуализация расчётов: " + LABELS[scheme], title),
        Paragraph("Новая серия • GCC 14.2, Release (-O3), один поток", bold),
        Paragraph(explanations[scheme], body),
        Paragraph("Источник: results/table.csv и results/raw. Время текущего локального "
                  "расчёта не смешивается со временем прежнего кластерного запуска.", body),
    ]
    table = [["N", "L1 (Торо 2)", "L∞", "T, с"]]
    table += [[r["N"], f"{float(r['L1']):.6g}", f"{float(r['Linf']):.6g}",
               f"{float(r['cpu_s']):.6g}"] for r in rows]
    grid = Table(table, colWidths=[60, 145, 145, 145])
    grid.setStyle(TableStyle([
        ("FONTNAME", (0,0), (-1,-1), "ExamBody"),
        ("FONTNAME", (0,0), (-1,0), "ExamBold"),
        ("FONTSIZE", (0,0), (-1,-1), 10),
        ("BACKGROUND", (0,0), (-1,0), colors.HexColor("#e4edf5")),
        ("ROWBACKGROUNDS", (0,1), (-1,-1), [colors.white, colors.HexColor("#f5f7f8")]),
        ("BOTTOMPADDING", (0,0), (-1,-1), 7),
        ("TOPPADDING", (0,0), (-1,-1), 7),
        ("ALIGN", (0,0), (-1,-1), "RIGHT"),
    ]))
    story.extend([grid, Spacer(1, 13)])
    if scheme != "semenov":
        with fitz.open(HW / "fig" / f"{scheme}_updated_toro2.pdf") as plot:
            pix = plot[0].get_pixmap(matrix=fitz.Matrix(2, 2))
            plot_image = io.BytesIO(pix.tobytes("png"))
        story += [Image(plot_image, width=495, height=153),
                  Paragraph("Профили плотности, скорости и давления: Торо 2.", body)]
    story += [
        Paragraph(f"Контроли текущей серии: {passed} из {total} выполнено.", bold),
        Paragraph("Полная сводка: results/compare/controls.csv. Причины прежних отказов "
                  "и изменения: docs/EXAM_FIXES.md.", body),
        Paragraph("Важно: далее сохранён первоначальный отчёт по прежней серии. Его отказы, "
                  "графики и время относятся к старой версии, а не к результатам на этой странице.", bold),
    ]
    doc.build(story)
    buffer.seek(0)
    current = PdfReader(buffer)
    assert len(current.pages) == 1, "appendix should fit one page"
    writer = PdfWriter()
    writer.append(current)
    writer.append(PdfReader(HW / "history" / f"{scheme}.pdf"))
    with (HW / f"{scheme}.pdf").open("wb") as stream:
        writer.write(stream)


def main():
    with (RESULTS / "table.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    with (RESULTS / "compare/controls.csv").open() as stream:
        controls = list(csv.DictReader(stream))
    for scheme in SCHEMES:
        selected = sorted((r for r in rows if r["scheme"] == scheme and r["test"] == "toro2"),
                          key=lambda r: int(r["N"]))
        lines = [
            r"\begin{center}{\Large\bfseries Актуализация расчётов: " + LABELS[scheme] + r"}\end{center}",
            r"\textbf{Текущая версия.} " + NOTES[scheme],
            r"Расчёт выполнен локально, GCC 14.2, Release ($-O3$), один поток. "
            r"Таблица и рисунок получены из новой серии, "
            r"\texttt{results/table.csv} и \texttt{results/raw}. Время предыдущего кластерного запуска с новым не смешивается.",
            r"\begin{center}\begin{tabular}{rrrr}\hline",
            r"$N$ & $L_1$ (Торо 2) & $L_\infty$ & $T$, с \\ \hline",
        ]
        for row in selected:
            lines.append(f"{row['N']} & {float(row['L1']):.6g} & {float(row['Linf']):.6g} & "
                         f"{float(row['cpu_s']):.6g}" + r" \\")
        lines.append(r"\hline\end{tabular}\end{center}")
        if scheme != "semenov":
            row = next(r for r in selected if int(r["N"]) == (200 if scheme == "maccormack" else 100))
            run = RESULTS / "raw/toro2" / scheme / f"{row['flux']}_N{row['N']}_C{row['CFL']}"
            with (run / "profile_final.csv").open() as stream:
                profile = list(csv.DictReader(stream))
            fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.2))
            for ax, key in zip(axes, ("rho", "u", "p")):
                x = [float(p["x"]) for p in profile]
                ax.plot(x, [float(p[f"{key}_exact"]) for p in profile], "--", color="#333333", label="Exact")
                ax.plot(x, [float(p[key]) for p in profile], color="#175c97", label="Numerical")
                ax.set(xlabel="x", ylabel=key)
                ax.grid(alpha=.2)
            axes[0].legend(fontsize=7)
            fig.tight_layout()
            fig.savefig(HW / "fig" / f"{scheme}_updated_toro2.pdf")
            plt.close(fig)
            lines += [r"\begin{center}\includegraphics[width=0.98\textwidth]{fig/" +
                      scheme + r"_updated_toro2.pdf}\end{center}"]
        prefix = "semenov_" if scheme == "semenov" else scheme + "/"
        check_rows = [r for r in controls if r["check"].startswith(prefix)
                      or (scheme == "maccormack" and r["check"].startswith("maccormack_k0/"))]
        passed = sum(r["status"] == "pass" for r in check_rows)
        create_pdf(scheme, selected, passed, len(check_rows))
        lines.append(r"\textbf{Контроли текущей серии:} " + f"{passed} из {len(check_rows)} выполнено. "
                     r"Полная сводка: \texttt{results/compare/controls.csv}.")
        lines.append(r"\medskip\textbf{Важно:} далее сохранён первоначальный отчёт по прежней серии. "
                     r"Его отказы, измерения времени и графики относятся к старой версии, "
                     r"а не к результатам на этой странице.")
        (HW / f"{scheme}_updated.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
        source = HW / f"{scheme}.tex"
        text = source.read_text(encoding="utf-8")
        include = r"\input{" + scheme + r"_updated.tex}"
        if include not in text:
            text = text.replace(r"\begin{document}", r"\begin{document}" + "\n" + include +
                                "\n" + r"\newpage", 1)
            source.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
