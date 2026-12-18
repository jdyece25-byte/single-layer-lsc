"""Original wavelength-domain OI for the same ideal-PV designs as Figures 7 and 8."""
import csv
from itertools import product
from pathlib import Path
import runpy
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
from figure_data import Data, Design, GAINS, Q_VALUES, SWEEPS, arguments, plt
from figure_style import INK


def peaks(data, rows):
    # p_lambda is a photon density of unit area. OI* / max(p_lambda) has units of nm.
    if data.results is not None:
        from ideal_sweep import recomputed_spectra
        _, _, emission = recomputed_spectra(data, rows)
        return emission.max(axis=1)
    with (HERE / "peaks219.csv").open(newline="", encoding="utf-8") as file:
        records = list(csv.DictReader(file))
    lookup = {(int(r["G"]), int(r["Q_pct"]), r["axis"], int(r["target_pct"])):
              float(r["peak_per_nm"]) for r in records}
    if len(records) != len(lookup) or len(lookup) != len(rows):
        raise ValueError("Expected one emission peak per retained optimum")
    return np.array([lookup[r.G, r.design.q_pct, r.axis, r.target_pct] for r in rows])


def main():
    args = arguments(__file__, sweep=True)
    data = Data(8, args.results)
    rows = [data.best(Design(0, g, q), mode)
            for mode, q, g in product(SWEEPS, Q_VALUES, GAINS)]
    peak = peaks(data, rows)
    if not np.all(np.isfinite(peak) & (peak > 0)):
        raise ValueError("An emission peak is missing or invalid")
    oi = np.array([r.OI for r in rows]) / peak
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.65))
    fig.subplots_adjust(left=.085, right=.902, bottom=.14, top=.91, wspace=.12)
    upper = np.ceil(oi.max())
    for i, (ax, values) in enumerate(zip(axes, oi.reshape(2, len(Q_VALUES), len(GAINS)))):
        mesh = ax.pcolormesh(values, vmin=0, vmax=upper, cmap="Blues",
                             linewidth=.65, edgecolors="white")
        ax.set_xticks(np.arange(len(GAINS))+.5, GAINS)
        ax.set_yticks(np.arange(len(Q_VALUES))+.5, Q_VALUES if not i else [])
        ax.set_xlabel("Geometric gain, G", fontsize=10)
        if not i:
            ax.set_ylabel("Quantum yield, Q (%)", fontsize=10)
        ax.set_title(f"({'ab'[i]})  {SWEEPS[i]} sweep", loc="left", size=11, weight="bold")
        ax.tick_params(length=0, labelsize=9, pad=4)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for (y, x), val in np.ndenumerate(values):
            ax.text(x+.5, y+.5, f"{val:.2f}", ha="center", va="center",
                    fontsize=8.2, color="white" if val > .62*upper else INK)
    bar = fig.colorbar(mesh, cax=fig.add_axes([.925, .14, .015, .77]))
    bar.set_label("OI (nm)", fontsize=10)
    bar.outline.set_visible(False)
    caption = ("Figure S2. Original overlap integral (OI, nm) at the highest PCE found in "
               "each (a) SWA and (b) AVT sweep for ideal PV cells at 300 K and a waveguide "
               f"thickness of 0.10 cm. Each cell represents 17 targets with {data.starts} starts "
               "per target. Both panels use the same color scale.")
    for ext in ("pdf", "svg", "png"):
        fig.savefig(args.out / f"FigureS2.{ext}", dpi=600, bbox_inches="tight", pad_inches=.07)
    plt.close(fig)
    (args.out / "FigureS2-caption.txt").write_text(caption + "\n", encoding="utf-8")
    with (args.out / "FigureS2.csv").open("w", newline="", encoding="utf-8") as file:
        tab = csv.writer(file)
        tab.writerow(["G", "Q_pct", "sweep", "target_pct", "PCE_pct", "stationary",
                      "OI_star_pct", "OI_nm"])
        for r, value in zip(rows, oi):
            tab.writerow([r.G, r.design.q_pct, r.axis, r.target_pct, r.pce, r.stationary,
                          100*r.OI, value])
    print(f"Figure S2 verified {data.count} targets and {len(rows)} sweep optima.")


if __name__ == "__main__":
    main()
