"""Typesetting and shared panel geometry for full-width manuscript figures."""

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, NullLocator, ScalarFormatter
import numpy as np

from figure_data import Design, GAINS, Q_VALUES, SWEEPS, TARGETS

INK = "#1a2532"
BLUE = "#175c9b"
RED = "#c44821"
TEAL = "#007569"
GRAY = "#62707f"
G_COLORS = ["#214580", "#156fa1", "#008477", "#6d8c23", "#d8810d", "#bc4635", "#69317d"]
MARKERS = ("o", "s", "^", "D", "v", "P", "X")
Q_COLORS = ["#402670", "#344791", "#1a659e", "#007e94", "#008876",
            "#52943e", "#b49012", "#d7661c", "#bc3425"]
Q_CMAP = mpl.colors.ListedColormap(Q_COLORS)
Q_NORM = mpl.colors.BoundaryNorm(np.arange(5, 96, 10), len(Q_VALUES))

mpl.rcParams.update({
    "font.family": "Arial", "font.size": 8, "mathtext.fontset": "stixsans",
    "pdf.fonttype": 42, "svg.fonttype": "none", "axes.unicode_minus": True,
    "text.color": INK, "axes.edgecolor": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.linewidth": 0.65,
    "axes.labelsize": 8.3, "axes.labelpad": 2.2,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.axisbelow": True, "axes.xmargin": 0.05, "axes.ymargin": 0.09,
    "xtick.labelsize": 7.3, "ytick.labelsize": 7.3,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.major.pad": 2.0, "ytick.major.pad": 2.0,
    "xtick.major.width": 0.65, "ytick.major.width": 0.65,
    "legend.frameon": False, "legend.fontsize": 7.3,
    "lines.linewidth": 1.1, "lines.markersize": 3.1,
    "lines.markeredgewidth": 0.65, "lines.solid_capstyle": "round",
})


def plate(rows, cols, height, *, bottom=0.16, top=0.91, right=0.98,
          wspace=0.42, hspace=0.62):
    fig, axes = plt.subplots(rows, cols, figsize=(7.2, height), squeeze=False)
    fig.subplots_adjust(left=0.078, right=right, bottom=bottom, top=top,
                        hspace=hspace, wspace=wspace)
    return fig, list(axes.flat)


def frame(ax, letter, xlabel, ylabel):
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.text(0, 1.068, f"({letter})", transform=ax.transAxes,
            fontsize=9.5, fontweight="bold", va="bottom")
    ax.grid(axis="y", color="#e1e5ea", linewidth=0.47)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 4), useOffset=False)
    ax.yaxis.get_offset_text().set_x(0.22)


def header(ax, text):
    ax.text(1, 1.075, text, transform=ax.transAxes, fontsize=7.6,
            va="bottom", ha="right", color=GRAY)


def awaiting(ax):
    ax.set_axis_off()
    ax.text(0.5, 0.5, "Awaiting completed sweeps", color=GRAY, ha="center",
            va="center", transform=ax.transAxes, fontsize=7.5)


def tick_grid(ax, values):
    left, right = ax.get_xlim()
    ticks = [x for x in values if left <= x <= right]
    if ticks:
        ax.set_xticks(ticks)


def percent_ticks(ax):
    left, right = ax.get_xlim()
    tick_grid(ax, TARGETS if right - left < 30 else range(10, 91, 20))


def gain_ticks(ax):
    ax.set_xscale("log", base=2)
    tick_grid(ax, GAINS)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_locator(NullLocator())


def legend(fig, handles, center, *, cols=None, size=7.5, gap=1.5, line=2.4):
    return fig.legend(handles=handles, loc="center", bbox_to_anchor=center,
                      ncol=cols or len(handles), handlelength=line, borderpad=0,
                      borderaxespad=0, columnspacing=gap, handletextpad=0.5, fontsize=size)


def q_colorbar(fig, x, lower, upper):
    axis = fig.add_axes([x, lower, 0.012, upper - lower])
    bar = fig.colorbar(mpl.cm.ScalarMappable(norm=Q_NORM, cmap=Q_CMAP),
                       cax=axis, ticks=Q_VALUES, orientation="vertical")
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, pad=2.1, labelsize=7.0)
    bar.ax.set_title("Q (%)", fontsize=7.8, pad=4)


def qcolor(q):
    return Q_COLORS[Q_VALUES.index(q)]


def sweep_key():
    return [
        Line2D([], [], ls="-", marker="o", color=INK, label="SWA optimum"),
        Line2D([], [], ls="--", marker="s", mfc="white", color=INK, label="AVT optimum"),
    ]


def gain_key(n=7):
    return [Line2D([], [], color=color, marker=marker, label=f"G = {g}")
            for g, color, marker in list(zip(GAINS, G_COLORS, MARKERS))[:n]]


def values(rows, key, scale=1.0):
    return np.array([getattr(row, key) * scale if row else np.nan for row in rows])


def target_grid(data, design, axis):
    return [data.cases[design].get((axis, i)) for i in TARGETS]


def rise_fall(ax, data, mask, axis, letter):
    """Classify observed adjacent differences, including reversals near a peak."""
    rows = target_grid(data, Design(mask, 8, 90), axis)
    if not any(rows):
        awaiting(ax)
        return []
    x = np.asarray(TARGETS)
    y = values(rows, "pce")
    frame(ax, letter, f"{axis} (%)", "PCE (%)")
    intervals = []
    for i, delta in enumerate(np.diff(y)):
        if not np.isfinite(delta):
            continue
        if delta > 0:
            trend, color, ls = "increase", BLUE, "-"
        elif delta < 0:
            trend, color, ls = "decrease", RED, "--"
        else:
            trend, color, ls = "unchanged", GRAY, ":"
        ax.plot(x[i:i + 2], y[i:i + 2], color=color, ls=ls, lw=1.4)
        intervals.append(dict(panel=letter, axis=axis, start_pct=x[i], end_pct=x[i + 1],
                              delta_pce_pp=delta, change=trend))
    ax.scatter(x, y, s=7.5, c=INK, edgecolors="white", linewidths=0.35, zorder=3)
    percent_ticks(ax)
    return intervals


def change_key():
    return [Line2D([], [], ls=ls, lw=1.4, color=c, label=label)
            for ls, c, label in [("-", BLUE, "Increasing PCE"), ("--", RED, "Decreasing PCE")]]


def trend_text(intervals):
    """Compress consecutive increments into ranges without imposing monotonicity."""
    sentences = []
    for mode in SWEEPS:
        runs = []
        for item in (item for item in intervals if item["axis"] == mode):
            if not runs or runs[-1][0] != item["change"] or runs[-1][2] != item["start_pct"]:
                runs.append([item["change"], item["start_pct"], item["end_pct"]])
            else:
                runs[-1][2] = item["end_pct"]
        for name, action in [("increase", "increases"), ("decrease", "decreases"),
                             ("unchanged", "is constant")]:
            spans = [f"{lo}–{hi}%" for trend, lo, hi in runs if trend == name]
            if spans:
                sentences.append(f"PCE {action} over {mode} " + ", ".join(spans) + ".")
    return " ".join(sentences)


def maxima_panel(ax, data, mask, letter, by_gain):
    """Compare PCE maxima across devices. Missing designs create gaps."""
    panel_gains = getattr(data, "panel_gains", GAINS[:-1])
    if by_gain:
        for q in Q_VALUES:
            rows = [data.best(Design(mask, g, q)) for g in panel_gains]
            ax.plot(panel_gains, values(rows, "pce"), color=qcolor(q), marker="o")
    else:
        for g, color, marker in zip(GAINS, G_COLORS, MARKERS):
            rows = [data.best(Design(mask, g, q)) for q in Q_VALUES]
            ax.plot(Q_VALUES, values(rows, "pce"), color=color, marker=marker, mfc="white")
    if not ax.has_data() or not np.isfinite(ax.dataLim.x0):
        awaiting(ax)
        return
    frame(ax, letter, "Geometric gain, G" if by_gain else "Q (%)", "Best PCE (%)")
    if by_gain:
        gain_ticks(ax)
    else:
        percent_ticks(ax)


def overlap_panel(ax, data, letter, by_gain):
    """The stored OI field is the dimensionless modified overlap integral, OI*."""
    panel_gains = getattr(data, "panel_gains", GAINS[:-1])
    mask = getattr(data, "pv_mask", 0)
    if by_gain:
        for q in Q_VALUES:
            for axis in SWEEPS:
                rows = [data.best(Design(mask, g, q), axis) for g in panel_gains]
                line_pair(ax, panel_gains, rows, axis, qcolor(q), "o")
    else:
        for g, color, marker in zip(panel_gains, G_COLORS, MARKERS):
            for axis in SWEEPS:
                rows = [data.best(Design(mask, g, q), axis) for q in Q_VALUES]
                line_pair(ax, Q_VALUES, rows, axis, color, marker)
    if not np.isfinite(ax.dataLim.x0):
        awaiting(ax)
        return
    frame(ax, letter, "Geometric gain, G" if by_gain else "Q (%)", "OI* (%)")
    if by_gain:
        gain_ticks(ax)
    else:
        percent_ticks(ax)


def line_pair(ax, x, rows, axis, color, marker):
    swa = axis == "SWA"
    ax.plot(x, values(rows, "OI", 100), color=color, marker=marker if swa else "s",
            lw=0.93, ms=3.2 if swa else 2.7, ls="-" if swa else "--",
            mfc=color if swa else "white")


def maxima_table(data):
    return [dict(selection=mode or "both", **winner.summary())
            for design in data.cases for mode in (*SWEEPS, None)
            if (winner := data.best(design, mode))]


# Shared 0–20% scale. Keep zero black and increase lightness toward warm ivory.
PCE_CMAP = mpl.colors.LinearSegmentedColormap.from_list("PCE", [
    "#000000", "#21192b", "#41304a", "#654562", "#895975", "#ad7080",
    "#cb8a84", "#dfa687", "#edc28f", "#f7dfa9", "#fff8e7"])


def pce_ink(color):
    rgb = np.array(color[:3])
    linear = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4)
    luminance = linear @ [.2126, .7152, .0722]
    return "black" if luminance > .179 else "white"


def pce_map(ax, data, *, compact=False):
    """One simulated grid cell per (G, Q), without fitting or interpolation."""
    grid = [[data.best(Design(data.pv_mask, g, q)) for g in GAINS] for q in Q_VALUES]
    values = np.array([[r.pce for r in row] for row in grid])
    # A common 0–20% scale for ideal and nonideal PV. Do not clip larger values.
    high = max(20, 2*np.ceil(values.max()/2))
    mesh = ax.pcolormesh(np.arange(len(GAINS)+1)-.5, np.arange(len(Q_VALUES)+1)-.5,
                         values, cmap=PCE_CMAP, vmin=0, vmax=high, shading="flat",
                         edgecolors="white", linewidth=.6)
    size = 7.15 if compact else 11
    for i, row in enumerate(grid):
        for j, r in enumerate(row):
            ax.text(j,i,f"{r.pce:.2f}",ha="center",va="center",fontsize=size,
                    color=pce_ink(PCE_CMAP(mesh.norm(r.pce))))
    ax.set_xticks(range(len(GAINS)), GAINS)
    ax.set_yticks(range(len(Q_VALUES)), Q_VALUES)
    ax.set_xlabel("Geometric gain, G", fontsize=size+1)
    ax.set_ylabel("Quantum yield, Q (%)", fontsize=size+1)
    ax.tick_params(length=0, pad=3, labelsize=size, colors="black")
    for spine in ax.spines.values():
        spine.set_visible(False)
    bar = ax.figure.colorbar(mesh, ax=ax, fraction=.045, pad=.035, aspect=18)
    bar.set_label("Best PCE (%)", fontsize=size+1)
    bar.ax.tick_params(labelsize=size)
    bar.outline.set_visible(False)
    return [r.summary() for row in grid for r in row]
