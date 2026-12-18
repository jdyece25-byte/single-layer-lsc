"""Figures 5 and 6. Matched SWA and AVT sweeps for the ideal reference device."""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from balance import balance_rows, draw_balance
from matplotlib.patches import Rectangle

from figure_data import plt, Design, SWEEPS, TARGETS, publish
from figure_style import (
    BLUE, TEAL, frame, percent_ticks,
    target_grid,
)


def recomputed_spectra(data, rows):
    """Use the winning endpoints of this exact 219-start run."""
    import json
    import sqlite3
    from contextlib import closing
    from scipy.constants import h, c, e, k

    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "raw data" / "src"))
    from validate import direct_log_shape
    from solver import SOLAR

    energy, weights = SOLAR[:, :2].T
    wavelength = (h * c / e * 1e9 / energy)[::-1]
    absorptance, emission = [], []
    source = data.results.with_name("starts.sqlite").resolve()
    with closing(sqlite3.connect(source.as_uri() + "?mode=ro", uri=True)) as db:
        for row in rows:
            key = json.dumps([row.G, row.t, row.Q, row.mask, row.axis, row.target_pct])
            record = db.execute("SELECT endpoints FROM results WHERE target=?", (key,)).fetchone()
            if not record or len(endpoints := json.loads(record[0])) != data.starts:
                raise ValueError(f"Missing endpoints for {key} in {source}")
            best = max(endpoints, key=lambda item: item["pce"])
            np.testing.assert_allclose([best["pce"], best["Eg"]], [row.pce, row.Eg], rtol=1e-10)
            log_a = direct_log_shape(np.array(best["parameters"])) + best["log_amplitude"]
            a = -.96 * np.expm1(-row.t * np.exp(np.minimum(log_a, 12)))
            np.testing.assert_allclose(a @ SOLAR[:, 2], row.SWA, atol=1e-8)
            # Kennard–Stepanov photon density and the energy-to-wavelength Jacobian.
            log_p = log_a + 2 * np.log(energy) - energy * e / (k * 300)
            p = np.exp(log_p - log_p.max())
            p /= p @ weights
            absorptance.append(a[::-1])
            emission.append((p * energy)[::-1] / wavelength)
    return wavelength, np.array(absorptance), np.array(emission)


def spectra(data, rows):
    if data.results is not None:
        return recomputed_spectra(data, rows)
    path = Path(__file__).with_name("spectra219.npz")
    # Archive order is SWA then AVT, each from 10 to 90% in 5% steps.
    with np.load(path) as archive:
        for name, field in (("pce", "pce"), ("eg", "Eg")):
            np.testing.assert_allclose(archive[name], [getattr(r, field) for r in rows], rtol=1e-10)
        return archive["wavelength_nm"], archive["absorptance"], archive["emission_per_nm"]


# Only the spectral overlays are subsampled. The trend panels use all targets.
DISPLAY_TARGETS = tuple(range(10, 91, 20))
COLORS = ("#522a92", "#006cc0", "#00865b", "#da7400", "#be1743")


def spectrum_panel(ax, letter, axis, wavelength, absorption, emission):
    frame(ax, letter, "Wavelength (nm)", "")
    ax.texts[0].set_x(-.014 / .851)
    ax.text(.040, 1.109, f"{axis} targets", transform=ax.transAxes,
            fontsize=8.4, fontweight="bold", va="center")
    selected = [list(TARGETS).index(target) for target in DISPLAY_TARGETS]
    absorption, emission = absorption[selected], emission[selected]
    norm = emission / emission.max(axis=1, keepdims=True)
    # All rows share the same wavelength axis and local 0–1 scale.
    last = wavelength[np.any((absorption > 1e-4) | (norm > 1e-4), axis=0)][-1]
    ax.set_xlim(250, min(4150, 200 * np.ceil((last + 50) / 200)))
    step = 1.6
    offsets = step * np.arange(len(selected))[::-1]
    ax.set_ylim(-.30, offsets[0] + 1.17)
    ax.set_yticks([b + y for b in offsets for y in (0, 1)], ["0", "1"] * len(selected))
    ax.yaxis.tick_right()
    ax.tick_params(axis="y", length=0, pad=3, labelsize=6.5)
    ax.spines["left"].set_visible(False)
    ax.grid(False)
    for j, (target, color, base) in enumerate(zip(DISPLAY_TARGETS, COLORS, offsets, strict=True)):
        # Translate the pair together after normalizing the emission only.
        ax.hlines(base, *ax.get_xlim(), color="#ccd4dc", linewidth=.45, zorder=0)
        ax.add_patch(Rectangle((-.076, base + .015), .064, .97,
                               transform=ax.get_yaxis_transform(), facecolor=color,
                               edgecolor="none", clip_on=False))
        ax.text(-.044, base + .5, f"{target}%", transform=ax.get_yaxis_transform(),
                va="center", ha="center", color="white", weight="bold", fontsize=7.2)
        ax.plot(wavelength, base + absorption[j], color=color, lw=1.02, zorder=2)
        ax.fill_between(wavelength, base, base + norm[j], color=color, alpha=.14, lw=0)
        ax.plot(wavelength, base + norm[j], color=color, lw=1.0, ls=(0, (2.6, 1.5)), zorder=3)
    handles = [Line2D([], [], color="#263949", ls=ls, lw=1.25, label=name)
               for ls, name in [("-", "Absorptance"), ("--", "Normalized emission")]]
    ax.legend(handles=handles, loc="center right", bbox_to_anchor=(1, 1.109),
              ncol=2, fontsize=7.6, handlelength=2.25, handletextpad=.55,
              borderaxespad=0, borderpad=0, columnspacing=1.25, frameon=False)


def draw_sweep(fig, data, mode, metrics, wavelength, absorption, emission,
               bottom=0, height=1, letters="abcd"):
    other = "SWA" if mode=="AVT" else "AVT"
    rows = [data.cases[Design(data.pv_mask, 8, 90)][mode,t] for t in TARGETS]
    ids = {t:i+(len(TARGETS) if mode=="AVT" else 0) for i,t in enumerate(TARGETS)}
    x = np.array(TARGETS)
    mid, low, high = draw_balance(fig, metrics, mode, bottom=bottom, height=height)
    pts = [(dict(panel="a", id=ids[t]), mid, t, r.pce, (t-2.1, low, t+2.1, high))
           for t, r in zip(TARGETS, rows)]
    for letter, left, field, ylabel, color, marker in [
            ("b", .532, other, f"{other} (%)", BLUE, "o"),
            ("c", .798, "Eg", r"PV bandgap, $E_{\mathrm{g}}$ (eV)", TEAL, "s")]:
        ax = fig.add_axes([left, bottom+height*.607, .179, height*.326])
        frame(ax, letter, f"{mode} (%)", ylabel)
        ax.texts[0].remove()
        y = [getattr(r, field) * (100 if field != "Eg" else 1) for r in rows]
        ax.plot(x, y, marker=marker, color=color, mfc="white", lw=1.15, ms=3.3)
        percent_ticks(ax)
        pts.extend((dict(panel=letter, id=ids[t]), ax, t, v, None) for t, v in zip(TARGETS, y))
    for letter, left in zip(letters, (.083, .532, .798)):
        fig.text(left, bottom+height*.964, f"({letter})", fontsize=9.5, weight="bold")
    d = fig.add_axes([.54, bottom+height*.108, .424, height*.346])
    spectrum_panel(d, letters[3], mode, wavelength, absorption, emission)
    d.xaxis.set_major_locator(MultipleLocator(500))
    d.texts[0].set_x(-.02)
    d.texts[1].set_x(.057)
    d.texts[1].set_fontsize(7.6)
    handles = [Line2D([], [], color=ink, ls=style, lw=1.1, label=label)
               for ink, style, label in [("#263949", "-", "Absorptance"),
                                         ("#263949", "--", "Normalized emission")]]
    d.legend(handles=handles, loc="center right", bbox_to_anchor=(1.02, 1.109),
             ncol=2, fontsize=7.15, handlelength=1.65, handletextpad=.35,
             borderaxespad=0, borderpad=0, columnspacing=1, frameon=False)
    for t, patch, label in zip(DISPLAY_TARGETS, d.patches, d.texts[2:], strict=True):
        patch.set_x(-.095)
        patch.set_width(.082)
        label.set_x(-.054)
        (l, b), (r, u) = d.transData.inverted().transform(patch.get_transform().transform([[0, 0], [1, 1]]))
        pts.append((dict(panel="d", id=ids[t]), d, (l+r)/2, (b+u)/2, (l, b-.08, d.get_xlim()[1], u+.08)))
    assert len(pts) == 56
    return pts


def draw(data, index):
    rows = [r for axis in SWEEPS for r in target_grid(data, Design(data.pv_mask,8,90), axis)]
    wavelength, absorption, emission = spectra(data, rows)
    metrics = balance_rows(data)
    fig = plt.figure(figsize=(8.4, 4.12))
    part = slice(index * len(TARGETS), (index + 1) * len(TARGETS))
    mode = SWEEPS[index]
    draw_sweep(fig, data, mode, metrics, wavelength, absorption[part], emission[part])
    caption = (
        f"Figure {5+index}. {mode} sweep with ideal PV at G = 8, Q = 90% and t = 0.10 cm. "
        "(a) Absorbed solar power, PCE and reabsorption probability per emitted photon. "
        f"(b) {SWEEPS[1-index]}. (c) PV bandgap. "
        "(d) Absorptance and peak-normalized emission at 10, 30, 50, 70 and 90%."
    )
    return fig, caption, {"balance": metrics[part]}
