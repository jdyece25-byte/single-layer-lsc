"""Solar power and reabsorption at the same optimized design as each PCE point."""
import csv
import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

import numpy as np
from figure_data import Design, SWEEPS, TARGETS


def balance_rows(data):
    rows = [data.cases[Design(data.pv_mask, 8, 90)][mode, t]
            for mode in SWEEPS for t in TARGETS]
    if data.results is None:
        with Path(__file__).with_name("balance219.csv").open(encoding="utf-8-sig") as f:
            values = [v for v in csv.DictReader(f) if int(v["mask"]) == data.pv_mask]
        if len(values) != len(rows):
            raise ValueError("Incomplete sweep balance")
        for v, r in zip(values, rows):
            assert (v["axis"], int(v["target_pct"])) == (r.axis, r.target_pct)
            np.testing.assert_allclose([float(v[k]) for k in ("pce","Eg")], [r.pce,r.Eg], rtol=1e-10)
        return [dict(mask=int(v["mask"]), axis=v["axis"], target_pct=int(v["target_pct"]),
                     **{key: float(v[key]) for key in ("pce","Eg","absorbed_W_m2","reabs_pct")})
                for v in values]

    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "raw data" / "src"))
    from solver import SOLAR, IRR
    from validate import direct_log_shape
    sun = SOLAR[:,4] * IRR["photons_m2_s"] * 1.602176634e-19
    np.testing.assert_allclose(sun.sum(), IRR["power_W_m2"])
    source = data.results.with_name("starts.sqlite").resolve()
    values = []
    with closing(sqlite3.connect(source.as_uri()+"?mode=ro", uri=True)) as db:
        for r in rows:
            key = json.dumps([r.G, r.t, r.Q, r.mask, r.axis, r.target_pct])
            record = db.execute("SELECT endpoints FROM results WHERE target=?", (key,)).fetchone()
            if not record or len(endpoints := json.loads(record[0])) != data.starts:
                raise ValueError(f"Missing endpoints for {key}")
            best = max(endpoints, key=lambda b:b["pce"])
            np.testing.assert_allclose([best["pce"], best["Eg"]], [r.pce,r.Eg], rtol=1e-10)
            log_a = direct_log_shape(np.array(best["parameters"])) + best["log_amplitude"]
            absorption = -.96 * np.expm1(-r.t * np.exp(np.minimum(log_a, 12)))
            np.testing.assert_allclose(absorption @ SOLAR[:,2], r.SWA, atol=1e-8)
            values.append(dict(mask=r.mask, axis=r.axis, target_pct=r.target_pct, pce=r.pce, Eg=r.Eg,
                               absorbed_W_m2=float(absorption @ sun), reabs_pct=100 * best["reabs"]))
    return values


def draw_balance(fig, records, mode, left=.083, width=.364, bottom=0, height=1):
    points = [v for v in records if v["axis"] == mode]
    assert [v["target_pct"] for v in points] == list(TARGETS)
    x = np.array(TARGETS)
    power, pce, reabs = (np.array([v[k] for v in points]) for k in ("absorbed_W_m2","pce","reabs_pct"))
    assert np.all((power > 0) & (power < 1001)) and np.all((reabs >= 0) & (reabs <= 100))
    nonideal = bool(points[0]["mask"])
    ink, muted = "#142e46", "#496073"
    blue, rust = "#096b9b", "#b54b20"
    peak = int(np.argmax(pce))
    highlight = sorted({0, peak, len(x)-1})

    scale = height

    def axis(y, height, limits, ticks, title):
        ax = fig.add_axes([left, bottom+scale*y, width, scale*height], xlim=(5, 96), ylim=limits)
        ax.set_xticks([])
        ax.set_yticks(ticks)
        ax.tick_params(axis="y", labelcolor=muted, color=muted)
        ax.set_ylabel(title, fontsize=7.7)
        ax.yaxis.set_label_coords(-.144 if nonideal else -.165, .5)
        for side in ("left", "bottom", "top"):
            ax.spines[side].set_color(muted)
        return ax

    top = axis(.726, .207, (0, 1140), [0, 500, 1000], "Absorbed power\n(W m$^{-2}$)")
    mid = axis(.366, .314, (0, 15.5) if nonideal else (2.7, 20.8),
               [0, 4, 8, 12] if nonideal else [4, 8, 12, 16], "PCE (%)")
    bot = axis(.108, .215, (96, 0) if nonideal else (53, 0), [0, 40, 80] if nonideal else [0, 20, 40], "Reabsorption\nprobability (%)")
    bot.spines["top"].set_visible(True)
    bot.spines["bottom"].set_visible(False)
    ticks = {10, 30, 50, 70, 90}
    if not nonideal and mode == "SWA":
        ticks.remove(50)
    bot.set_xticks(sorted(ticks | {x[peak]}))
    bot.tick_params(axis="x", length=0, pad=2.8, colors=muted)
    bot.set_xlabel(f"{mode} (%)")
    bot.get_xticklabels()[list(bot.get_xticks()).index(x[peak])].set(weight="bold", color=ink)
    mid.grid(axis="y", color="#dfe6ea", lw=.5)

    def cue(ax, y, col, sign, text):
        anchor = .45 if mode == "AVT" and ax is top else .046
        for symbol, size, color in [("o", 9.4, col), (sign, 5, "white")]:
            ax.plot(anchor, y, marker=symbol, ms=size, mfc=color, mec=color,
                    mew=.9, transform=ax.transAxes, zorder=9)
        ax.text(anchor+.039, y, text, transform=ax.transAxes, va="center", color=col,
                weight="bold", fontsize=7.45)

    def bars(ax, values, tint, color, fmt, up):
        ax.bar(x, values, 3.65, color=[color if j in highlight else tint
                                       for j in range(len(x))], ec="none")
        for j in highlight:
            ax.annotate(format(values[j], fmt), (x[j], values[j]),
                        ha="center", va="bottom" if up else "top",
                        xytext=(0, 1.7 if up else -1.9), textcoords="offset points",
                        color=color, weight="bold", fontsize=7.05)

    bars(top, power, "#88c5dd", blue, ".0f", True)
    bars(bot, reabs, "#f2ae86", rust, ".1f", False)
    cue(top, .848, blue, "+", "More sunlight absorbed")
    cue(bot, .15 if nonideal else .259, rust, "_", "Higher risk of reabsorption loss")
    mid.vlines(x[peak], mid.get_ylim()[0], pce[peak], lw=.8, ls=(0, (3, 2.5)), color="#7890a0")
    mid.plot(x, pce, "o-", lw=1.52, color=ink, mec="white", mew=.63, ms=3.65)
    mid.plot(x[peak], pce[peak], "o", ms=6.6, mec="white", mfc=ink)
    mid.plot(x[peak], pce[peak], "o", ms=2.45, mec="none", mfc="white")
    peak_text = f"Peak PCE  {pce[peak]:.2f}%"
    if nonideal:
        peak_text += f" at {x[peak]}% {mode}"
    mid.annotate(peak_text, (x[peak], pce[peak]), xytext=(0, 6),
                 textcoords="offset points", va="bottom", ha="left" if peak == 0 else "center", fontsize=8.3,
                 color=ink, weight="bold")
    dx, dy = (-15, 0) if nonideal and mode == "SWA" else (-4, -7)
    for j, ha, dx, dy in [(0, "left", 4, -5), (-1, "right", dx, dy)]:
        if j == peak:
            continue
        label = f"PCE {pce[j]:.2f}% at {x[j]}% {mode}" if nonideal else f"{pce[j]:.2f}%"
        if nonideal and j == 0:
            dx, dy = -5, -9
        clear_guide = dict(fc="white", ec="none", pad=.65) if nonideal and mode == "SWA" and j == 0 else None
        mid.annotate(label, (x[j], pce[j]), xytext=(dx, dy), textcoords="offset points", bbox=clear_guide,
                     va="center", ha=ha, color=ink, weight="bold", fontsize=7.25)
    # One selection per target across the two bars and the middle PCE marker.
    low, high = [mid.transData.inverted().transform(ax.transData.transform((10, y)))[1]
                 for ax, y in [(bot, bot.get_ylim()[0]), (top, top.get_ylim()[1])]]
    return mid, low, high


