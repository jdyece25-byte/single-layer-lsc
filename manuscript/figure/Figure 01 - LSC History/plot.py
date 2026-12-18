"""Annual WoS counts and selected LSC limit studies, manuscript Figure 1.

Input is the 29 November 2026 Core Collection export aggregated by final
publication year. Topic query TS=(Luminescent AND Solar AND Concentrator),
all available indexes, no document-type filters. Of 1,764 records, six were
dated 2027 and twelve had no final year. 2026 is incomplete.
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib.path import Path as LinePath

import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from output import arguments
OUT = arguments(__file__).out
CAPTION = (
    "Figure 1. Annual Web of Science publication counts and selected LSC studies. "
    "Rau et al. (2005) approached the single-junction Shockley–Queisser limit in a model "
    "with an ideal spectral reflector. Klimov et al. (2016) linked the LSC quality factor "
    "to the maximum concentration. Sychugov (2019) modeled optical efficiency using photon "
    "path lengths. In 2022, de Bruin and van Sark maximized photon absorption under visible "
    "transmission and color constraints. Their 2023 model calculates PCE for rectangular LSCs. "
    "Bar colors distinguish decades. Hatching denotes the incomplete count for 2026. "
    "The Topic query TS=(Luminescent AND Solar AND Concentrator) covered all available "
    "Core Collection indexes on 29 November 2026, without document-type filters. "
    "Of 1,764 records, 1,746 had a final publication year in 1976–2026. Six were "
    "dated 2027 and twelve lacked a final year."
)
COLORS = ("#496b8d", "#7c7898", "#438d82", "#ae625e", "#b88a43", "#687f99")
STUDIES = [
    (1976, "First LSC Proposal"),
    (1980, "Stokes-Shift Concentration Limit"),
    (2005, "Shockley–Queisser Limit for LSCs"),
    (2008, "7.1% Device PCE (Experiment)"),
    (2012, "KS-Coupled Multilayer PCE Limit"),
    (2016, r"LSC Quality Factor ($Q_{\mathrm{LSC}}$)"),
    (2017, "Transparent LSC Limit"),
    (2019, "Analytical Optical Efficiency Model"),
    (2022, "Optimal Absorption Spectrum"),
    (2023, "NumericalLSC Model"),
    (2025, "92-Luminophore Solar-Window Limit"),
]


def draw():
    with Path(__file__).with_name("year-counts.csv").open(encoding="utf-8-sig") as file:
        counts = {int(r["year"]): int(r["records"]) for r in csv.DictReader(file)}
    if sum(counts.values()) != 1746 or not all(1976 <= y <= 2026 for y in counts):
        raise ValueError("Check the frozen WoS export and publication-year filter")

    plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "pdf.fonttype": 42,
                         "text.hinting": "none"})
    fig, ax = plt.subplots(figsize=(9.5, 6.4))
    fig.subplots_adjust(left=0.9 / 9.5, right=1 - 0.24 / 9.5, bottom=0.12, top=0.99)
    for year, count in counts.items():
        bar = ax.bar(year, count, width=0.78, color=COLORS[(year - 1970) // 10],
                     edgecolor="white", lw=0.3)[0]
        if year == 2026:
            bar.set(hatch="///", edgecolor="#34495e")
    ax.set(xlim=(1953.5, 2026.65), ylim=(0, 228))
    ax.set_xlabel("Publication Year", fontsize=17)
    ax.set_ylabel("WoS Records per Year", fontsize=17)
    ax.set_xticks([1970, 1980, 1990, 2000, 2010, 2020, 2026])
    ax.set_yticks(range(0, 201, 25))
    ax.tick_params(labelsize=15)
    ax.spines[["top", "right"]].set_visible(False)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    # Preserve equal year spacing for the bars. The two early labels sit above
    # their years, so their leaders can drop vertically without crossing.
    px = fig.dpi / 72
    dx = (ax.get_xlim()[1] - ax.get_xlim()[0]) / ax.bbox.width
    dy = ax.get_ylim()[1] / ax.bbox.height
    height = 25 * px
    gap = (ax.bbox.height - len(STUDIES) * height) / (len(STUDIES) + 1)
    previous = ax.get_xlim()[0]
    for i, (year, title) in enumerate(STUDIES):
        left = {1976: ax.get_xlim()[0] + gap * dx, 1980: 1960.75}.get(year, year - 43)
        if left <= previous:
            raise ValueError("Study labels must remain in chronological order")
        previous = left
        y = (gap + i * (height + gap) + height / 2) * dy
        highlighted = year in (1976, 2008)
        lw = 2.0 if highlighted else 0.8
        stroke = lw * px
        pad = 5.5 * px
        label = ax.text(left + pad * dx, y, f"{year}  {title}", fontsize=16,
                        weight="bold", ha="left", va="center", zorder=6)
        size = label.get_window_extent(renderer)
        width = size.width + 2 * pad
        if gap <= 0 or size.height > height - 2 * stroke:
            raise ValueError(f"Insufficient label space for {year}")
        ax.add_patch(Rectangle(
            (left + stroke * dx / 2, y - (height - stroke) * dy / 2),
            (width - stroke) * dx, (height - stroke) * dy,
            lw=lw, fc="#f3f3f3" if highlighted else "white", ec=".25", zorder=5, snap=False))
        x = left + width * dx
        top = counts.get(year, 0) + 1.2
        if year in (1976, 1980):
            if not left < year < x or (year == 1976 and x > 1979.25):
                raise ValueError("The 1980 leader must clear the 1976 label")
            route = [(year, y - height * dy / 2), (year, top)]
        else:
            if x >= year or y <= max((n for yr, n in counts.items() if x <= yr <= year), default=0) + 2.5:
                raise ValueError(f"Annotation does not clear the bars for {year}")
            route = [(x, y), (year, y), (year, top)]
        ax.add_patch(FancyArrowPatch(path=LinePath(route), arrowstyle="-|>", mutation_scale=10,
                                     lw=1.1, color=".2", zorder=3))
    (OUT / "Figure1-caption.txt").write_text(CAPTION + "\n", encoding="utf-8-sig")
    for ext in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"Figure1.{ext}", dpi=600, facecolor="white")
    plt.close(fig)
    print(f"Figure 1: {sum(counts.values())} records")


if __name__ == "__main__":
    draw()
