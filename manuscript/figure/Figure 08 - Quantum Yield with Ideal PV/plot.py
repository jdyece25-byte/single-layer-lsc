"""Figure 8. Quantum yield at fixed and variable geometric gain."""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

from figure_data import Design, Q_VALUES, SWEEPS, TARGETS, publish
from figure_style import (
    awaiting, frame, gain_key, legend, maxima_panel, maxima_table, overlap_panel,
    percent_ticks, plate, q_colorbar, qcolor, sweep_key, target_grid, values,
)


def draw(data):
    mask = getattr(data, 'pv_mask', 0)
    if not any(len(data.series(Design(mask, 8, q), mode)) >= 2
               for q in Q_VALUES for mode in SWEEPS):
        return None
    fig, ax = plate(2, 2, 5.2, bottom=0.225, top=0.925, right=0.915,
                    wspace=0.30, hspace=0.59)
    for i, mode in enumerate(SWEEPS):
        for q in Q_VALUES:
            rows = target_grid(data, Design(mask, 8, q), mode)
            if any(rows):
                ax[i].plot(TARGETS, values(rows, "pce"), marker="o", color=qcolor(q),
                           ms=2.8, lw=1.0)
        if ax[i].has_data():
            frame(ax[i], "ab"[i], f"{mode} (%)", "PCE (%)")
            percent_ticks(ax[i])
        else:
            awaiting(ax[i])
    q_colorbar(fig, 0.941, ax[0].get_position().y0, 0.925)
    maxima_panel(ax[2], data, mask, "c", by_gain=False)
    overlap_panel(ax[3], data, "d", by_gain=False)
    legend(fig, gain_key(), (0.5, 0.093), gap=1.2, line=1.8)
    legend(fig, sweep_key(), (0.5, 0.039))
    pv = "nonideal" if mask else "ideal"
    last_gain = data.panel_gains[-1] if hasattr(data, "panel_gains") else 32
    caption = (
        f"Figure 8. Quantum-yield dependence of {pv}-PV devices with thickness 0.10 cm. "
        "(a,b) SWA and AVT sweeps at G = 8 (3.2 × 3.2 × 0.10 cm³). "
        "(c) Best PCE across both sweeps at each Q for seven geometric gains. "
        "(d) Modified overlap integral (OI*) at the separate SWA and "
        f"AVT optima for G = 1–{last_gain}."
    )
    return fig, caption, {"maxima": maxima_table(data)}


if __name__ == "__main__":
    publish(__file__, 8, draw)
