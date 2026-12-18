"""Figure 7. Absolute dimensions at fixed G and gain-dependent ideal results."""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))


from figure_data import (
    Design, GAINS, Q_VALUES, SWEEPS, TARGETS, THICKNESSES, publish,
)
from figure_style import (
    awaiting, frame, legend, maxima_panel, maxima_table,
    overlap_panel, percent_ticks, q_colorbar, gain_key, G_COLORS, MARKERS, sweep_key, target_grid, values,
)
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np


BAR_COLORS = ["#274f7a", "#527bb5", "#419593", "#e9a036", "#bf532c"]


def sweeps(ax, data, axis, letter):
    for g, color, marker in zip(GAINS, G_COLORS, MARKERS):
        rows = target_grid(data, Design(getattr(data, "pv_mask", 0), g, 90, 10), axis)
        if any(rows):
            ax.plot(TARGETS, values(rows, "pce"), color=color, lw=0.95,
                    marker=marker, mfc="white", ms=3.0, zorder=3)
    if ax.has_data():
        frame(ax, letter, f"{axis} (%)", "PCE (%)")
        percent_ticks(ax)
    else:
        awaiting(ax)


def grouped_bars(ax, data):
    width = 1.63
    for i, t in enumerate(THICKNESSES):
        rows = [data.best(Design(getattr(data, "pv_mask", 0), 8, q, t)) for q in Q_VALUES]
        for q, row in zip(Q_VALUES, rows):
            if row:
                ax.bar(q + (i - 2) * width, row.pce, width=width * 0.95,
                       color=BAR_COLORS[i], lw=0, zorder=2)
    if not ax.has_data():
        awaiting(ax)
        return
    frame(ax, "c", "Q (%)", "Best PCE (%)")
    ax.margins(x=0.022)
    visible = [q for q in Q_VALUES if ax.get_xlim()[0] - 4 <= q <= ax.get_xlim()[1] + 4]
    ax.set_xticks(visible)
    ax.set_ylim(bottom=0)


def thickness_note(data):
    """Separate variability of independent searches from optical scaling."""
    if not data.complete:
        return ""
    ranges = []
    for q in Q_VALUES:
        best = [data.best(Design(getattr(data, "pv_mask", 0), 8, q, t)).pce for t in THICKNESSES]
        ranges.append(max(best) - min(best))
    note = (f"Across the five thicknesses at each Q, independently searched maxima "
            f"differed by at most {max(ranges):.6f} percentage points. "
            "This spread reflects finite optimization and provides no evidence of a "
            "physical thickness effect. ")
    return note


def draw(data):
    if not any(len(data.series(case, mode)) >= 2
               for case in data.cases if case.gain == 8 for mode in SWEEPS):
        return None
    fig = plt.figure(figsize=(7.2, 7.05))
    grid = fig.add_gridspec(3, 2, left=0.085, right=0.915, top=0.943, bottom=0.084,
                            hspace=0.82, wspace=0.30, height_ratios=[1.04, 0.85, 1.04])
    for i, axis in enumerate(SWEEPS):
        sweeps(fig.add_subplot(grid[0, i]), data, axis, "ab"[i])
    grouped_bars(fig.add_subplot(grid[1, :]), data)
    maxima_panel(fig.add_subplot(grid[2, 0]), data, getattr(data, "pv_mask", 0), "d", by_gain=True)
    overlap_panel(fig.add_subplot(grid[2, 1]), data, "e", by_gain=True)
    fig.axes[4].set_ylim(0, 20)
    fig.axes[4].set_yticks([0, 5, 10, 15, 20])
    legend(fig, gain_key(), (0.50, 0.664), gap=1.15, line=1.8)
    q_colorbar(fig, 0.941, 0.084, 0.332)
    thickness_key = [
        Patch(facecolor=BAR_COLORS[i], label=f"{t / 100:.2f} cm")
        for i, t in enumerate(THICKNESSES)
    ]
    legend(fig, thickness_key, (0.50, 0.613), gap=1.6, size=7.7)
    fig.axes[4].legend(handles=sweep_key(), loc="upper right", frameon=True, facecolor="white", edgecolor="none",
                       fontsize=7.3, handlelength=2.2, handletextpad=0.55,
                       labelspacing=0.38, borderaxespad=0.25)
    pv = "nonideal" if getattr(data, "pv_mask", 0) else "ideal"
    last_gain = data.panel_gains[-1] if hasattr(data, "panel_gains") else 32
    caption = (
        f"Figure 7. Geometry dependence with {pv} PV cells. (a,b) SWA and AVT sweeps "
        "at Q = 90% and thickness 0.10 cm. Colors indicate G = 1, 2, 4, 8, 16, 32 and 64. "
        "At fixed G, scaling all lengths and inversely scaling the absorption coefficient "
        "preserves optical depth in a lossless host. (c) Best PCE across both sweeps for "
        "each Q and thickness at G = 8. Bar colors distinguish the five thicknesses. "
        + thickness_note(data) +
        f"(d) Best PCE at G = 1–{last_gain} and thickness 0.10 cm. (e) Modified overlap integral "
        "(OI*), the emission-weighted single-pass absorptance at each sweep’s best PCE."
    )
    return fig, caption, {"maxima": maxima_table(data)}


if __name__ == "__main__":
    publish(__file__, 7, draw)
