"""Figure 10. PV nonidealities at n = 1, using the same gain and quantum-yield grid."""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

from figure_data import GAINS, SWEEPS, publish
from balance import balance_rows, draw_balance
from figure_style import pce_map, gain_key, legend, maxima_panel, maxima_table, q_colorbar, plt


def draw(data):
    mask = data.pv_mask
    data.panel_gains = GAINS
    metrics = balance_rows(data)
    fig = plt.figure(figsize=(8.4, 7.18))
    # Middle axes share the same target selection with both bars.
    for mode, letter, left in zip(SWEEPS, "ab", (.080, .577)):
        mid, lo, hi = draw_balance(fig, metrics, mode, left=left, width=.377,
                                   bottom=.463, height=.54)
        mid.set_label(letter)
        mid.selection_limits = (lo, hi)
        fig.text(left, .98, f"({letter})", weight="bold", fontsize=9.5)
    c = fig.add_axes([.074, .130, .156, .261], label="c")
    d = fig.add_axes([.348, .130, .157, .261], label="d")
    heat = fig.add_axes([.607, .130, .357, .261], label="e")
    heat.text(0, 1.068, "(e)", transform=heat.transAxes, fontsize=9.5,
              fontweight="bold", va="bottom")
    heat_rows = pce_map(heat, data, compact=True)
    maxima_panel(c, data, mask, "c", by_gain=True)
    maxima_panel(d, data, mask, "d", by_gain=False)
    q_colorbar(fig, .241, .130, .391)
    legend(fig, gain_key(), (0.5, 0.029), gap=1.25, line=1.95)
    caption = (
        "Figure 10. Nonideal PV at 300 K with ERE = 1%, n = 1, Rs = 1.059 Ω cm² and "
        "Rsh = 1915.51 Ω cm². The waveguide thickness is 0.10 cm. "
        "(a,b) Absorbed solar power (top), PCE (middle) and reabsorption probability per "
        "emitted photon (bottom) for the SWA and AVT sweeps at G = 8 and Q = 90%. "
        "The downward bars show probabilities, not energy losses. "
        "(c,d) Best PCE versus G and Q across both sweeps. "
        "(e) Best PCE (%) for the same 63 combinations of G and Q. "
        f"Of these maxima, {sum(r['stationary'] for r in heat_rows)} met the stationarity criterion."
    )
    maxima = maxima_table(data)
    boundary = sum(row["selection"] == "both" and row["Eg"] <= 0.300001 for row in maxima)
    if boundary:
        caption += (f" At {boundary} of the 63 device conditions, the highest-PCE "
                    "candidate reached the lower bandgap boundary of 0.30 eV.")
    return fig, caption, {"balance": metrics, "maxima": maxima, "heatmap": heat_rows}


if __name__ == "__main__":
    publish(__file__, 10, draw)
