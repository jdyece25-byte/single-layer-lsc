"""Figure 11. PV loss combinations and fixed-spectrum series-resistance losses."""

import csv
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

from figure_data import Design, MAP_GAINS, RS_OHM_M2, publish
from figure_style import PCE_CMAP, pce_ink, BLUE, GRAY, INK, RED, TEAL, legend, plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from scipy.constants import e, k
from scipy.optimize import brentq
import numpy as np

THERMAL_V = k * 300 / e


def comparison(ax, data, gain, norm):
    # Bits 0, 1 and 2 enable low ERE, series resistance and finite shunt resistance.
    masks = [[ere + 2*rs + 4*sh for rs in (0,1) for sh in (0,1)] for ere in (0,1)]
    grid = [[data.best(Design(mask, gain, 90)) for mask in row] for row in masks]
    cells = np.array([[r.pce for r in row] for row in grid])
    table = []
    cmap = PCE_CMAP
    ax.pcolormesh(np.arange(5)-.5, np.arange(3)-.5, cells, cmap=cmap, norm=norm,
                  edgecolors="white", linewidth=1)
    ax.set_ylim(1.5, -.5)
    for i, row in enumerate(grid):
        for j, result in enumerate(row):
            ink = pce_ink(cmap(norm(result.pce)))
            delta = result.pce-cells[0,0]
            table.append(dict(ERE_pct=(100,1)[i], n=1, Rs_enabled=j//2, Rsh_finite=j%2,
                              delta_vs_ideal_pp=delta, **result.summary()))
            ax.text(j,i-.105,f"{result.pce:.3f}",ha="center",va="center",
                    fontsize=8.2,weight="bold",color=ink)
            ax.text(j,i+.15,"Ideal" if i==j==0 else f"{delta:+.3f}".replace("-", "−"),
                    ha="center",va="center",fontsize=7.2,color=ink)
    ax.axvline(1.5,color="white",lw=3)
    if gain == MAP_GAINS[0]:
        for j,label in enumerate((r"$R_{\rm s}=0$",r"$R_{\rm s}=1.059$ Ω cm²")):
            ax.text(.5+2*j,-.91,label,ha="center",va="center",fontsize=8.3)
            ax.plot([2*j-.44,2*j+1.44],[-.78]*2,color=GRAY,lw=.55,clip_on=False)
        for j in range(4):
            label = r"$R_{\rm sh}=\infty$" if j%2==0 else r"$R_{\rm sh}=1915.51$"
            ax.text(j,-.66,label,ha="center",va="center",fontsize=7.0)
    ax.text(-.04,.50,f"G = {gain}",transform=ax.transAxes,ha="right",va="center",
            fontsize=8.3,weight="bold",color="black")
    ax.set_xticks([])
    ax.set_yticks([0,1],["ERE 100%", "ERE 1%"])
    ax.tick_params(length=0, labelsize=7.8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return table


def iv_curve(gain, case, jph, j0, resistance, area):
    """Parameterize the n = 1 diode by internal voltage U = V + J Rs.

    Convert current density to mA using the parallel PV area in cm².
    The derivative condition gives the maximum-power point.
    """
    if jph <= 0 or j0 <= 0:
        raise ValueError("The selected device must have positive photocurrent and J0")

    def current(u):
        return jph - j0 * np.expm1(u / THERMAL_V)

    def slope(u):
        derivative = -j0 * np.exp(u / THERMAL_V) / THERMAL_V
        return current(u) + (u - 2 * resistance * current(u)) * derivative

    voc = THERMAL_V * np.log1p(jph / j0)
    u_sc = brentq(lambda u: u - resistance * current(u), 0, voc, xtol=1e-14)
    u_mpp = brentq(slope, u_sc, voc, xtol=1e-14)
    u = np.sort(np.r_[np.linspace(u_sc, voc, 801), u_mpp])
    j = current(u)
    v = u - j * resistance
    idx = np.argmax(j * v)
    assert np.isclose(u[idx], u_mpp, atol=1e-10)
    assert abs(v[0]) < 1e-9 and abs(j[-1]) < 1e-8
    base = dict(G=gain, case=case, Rs_ohm_cm2=resistance*1e4, A_pv_cm2=area)
    curve = [dict(**base, V_V=x, I_mA=y*area/10) for x,y in zip(v,j)]
    mpp = dict(**base, Vmp_V=v[idx], Imp_mA=j[idx]*area/10, Pmp_mW=v[idx]*j[idx]*area/10)
    return curve, mpp


def iv_designs(data):
    # Cases 1 and 3 are independent optima. Case 2 reuses case 1 unchanged.
    inputs = {}
    if data.results is None:
        with Path(__file__).with_name("iv219.csv").open(encoding="utf-8") as f:
            for row in csv.DictReader(f):
                g, case = int(row["G"]), int(row["case"])
                if (g,case) in inputs or g not in MAP_GAINS or case not in (1,3):
                    raise ValueError(f"Unexpected I–V input for gain {g}, case {case}")
                inputs[g,case] = tuple(float(row[k]) for k in
                    ("jph_A_m2","j0_A_m2","Eg_eV","t_cm","A_top_cm2"))
    else:
        # The fixed-aperture experiment uses a distinct thickness for each gain.
        from itertools import product
        from figure_data import SWEEPS, TARGETS
        with data.results.with_name("iv.csv").open(encoding="utf-8-sig") as file:
            extra = list(csv.DictReader(file))
        grid = {(int(r["G"]), int(r["mask"]), r["axis"], int(r["target_pct"])): r for r in extra}
        expected = set(product((8,64), (0,2), SWEEPS, TARGETS))
        if len(extra) != len(expected) or set(grid) != expected:
            raise ValueError("Expected 136 additional fixed-aperture targets")
        for (g, mask, axis, target), row in grid.items():
            if (float(row["thickness_cm"]) != .1/g or float(row["Q"]) != .9
                    or int(row["starts"]) != 219 or abs(float(row[axis])-target/100)>1e-7):
                raise ValueError("Inconsistent I–V input conditions")
        for case, mask in [(1,0),(3,2)]:
            r = data.best(Design(mask,1,90))
            inputs[1,case] = (r.jph,r.j0,r.Eg,r.t,.16)
            for g in (8,64):
                row = max((grid[g,mask,a,t] for a,t in product(SWEEPS,TARGETS)),
                          key=lambda v: float(v["best_pce_pct"]))
                inputs[g,case] = (float(row["jph"]),float(row["j0"]),float(row["Eg"]),.1/g,.16)
    if set(inputs) != {(g,c) for g in MAP_GAINS for c in (1,3)}:
        raise ValueError("Missing I–V designs")
    return inputs


def draw(data):
    from matplotlib.patches import FancyArrowPatch
    import json
    path = Path(__file__).resolve().parents[3] / "raw data/data/irradiance.json"
    pin = json.loads(path.read_text())["power_W_m2"] * .16 * .1
    gains = MAP_GAINS
    fig=plt.figure(figsize=(8.4,6.9))
    labels=("Optimize without series resistance", "Add series resistance to the same design", "Reoptimize with series resistance")
    colors=("#12568e","#007865","#bb3720")
    markers=("o","s","^")
    maps=[fig.add_axes([.095,.683-.293*i,.394,.197]) for i in range(3)]
    axes=[fig.add_axes([.590,.683-.293*i,.392,.197]) for i in range(3)]
    fig.text(.014,.971,"(a)  Best PCE (%)",weight="bold",fontsize=10)
    fig.text(.54,.971,"(b)  Current–voltage curves",weight="bold",fontsize=10)
    table = []
    for panel,g in zip(maps,gains):
        table.extend(comparison(panel,data,g,Normalize(0,20)))
    fig.text(.292,.052,"Change from ideal at the same G (percentage points)",fontsize=7.2,ha="center")
    inputs = iv_designs(data)
    curves, maxima = [], []
    text_xy=[[(1.13,3.70),(.59,2.18),(.57,3.92)],
             [(1.13,3.71),(.52,3.90),(.38,2.19)],
             [(1.13,3.76),(.55,2.05),(1.15,2.09)]]
    for i,a in enumerate(axes):
        a.set(xlim=(0,1.72),ylim=(0,4.28),xticks=np.arange(0,1.7,.2),yticks=[0,1,2,3,4],ylabel="Current (mA)")
        a.tick_params(labelsize=7.2)
        a.grid(color="#dae1e8",lw=.4)
        a.text(.5,1.062,labels[i],horizontalalignment="center",weight="bold",transform=a.transAxes,fontsize=8.2)
        if i==2: a.set_xlabel("Terminal voltage (V)")
        if i:
            y=a.get_position().y1
            fig.add_artist(FancyArrowPatch((.786,y+.076),(.786,y+.036),transform=fig.transFigure,
                arrowstyle="-|>",mutation_scale=12,color="#31495e",lw=1.3))
        for j,g in enumerate(gains):
            case=i+1
            jph,j0,eg,thickness,area = inputs[g,3 if case==3 else 1]
            rows,peak = iv_curve(g,case,jph,j0,0 if case==1 else RS_OHM_M2,area/g)
            vm,im,power = (peak[k] for k in ("Vmp_V","Imp_mA","Pmp_mW"))
            peak.update(Eg_eV=eg,t_cm=thickness,PCE_pct=100*power/pin,
                        loss_pct=100*(1-power/(maxima[j]["Pmp_mW"] if i else power)))
            curves.extend(rows)
            maxima.append(peak)
            v=[r["V_V"] for r in rows]
            current=[r["I_mA"] for r in rows]
            col=colors[j]
            a.plot(v,current,color=col,lw=1.18,label=f"G = {g}")
            a.plot(vm,im,marker=markers[j],ms=4.2,mew=.95,mfc="white",color=col,zorder=4)
            a.annotate(f"{peak['PCE_pct']:.2f}%",xy=(vm,im),xytext=text_xy[i][j],color=col,
                       ha="center",va="center",fontsize=7.7,weight="bold",zorder=6,
                       arrowprops=dict(arrowstyle="-|>",color=col,lw=.82,shrinkB=2.6,shrinkA=1.0,mutation_scale=7))
    axes[0].legend(handles=[Line2D([],[],color=c,marker=m,mfc="white",ms=4,lw=1.2,label=f"G = {g}")
           for c,m,g in zip(colors,markers,gains)],loc="center right",bbox_to_anchor=(.951,.495),frameon=False,fontsize=7.6,
           handletextpad=.5,handlelength=1.8,borderaxespad=.6)
    basis = ("The separate I–V optimizations use a 0.16 cm² aperture and thicknesses of "
             "0.10, 0.0125 and 0.0015625 cm, respectively.")
    caption = (
        "Figure 11. PV losses for G = 1, 8 and 64 at Q = 90%, n = 1 and 300 K. "
        "(a) Highest PCE (%) across 34 SWA and AVT targets at a thickness of 0.10 cm. "
        "The lower number shows the change from ideal PV at the same G in percentage points. "
        "Independent searches give numerical candidates, so differences between cells "
        "do not isolate the effect of a loss at fixed design. "
        "Each pair of rows compares ERE of 100% and 1%. The left and right column pairs "
        "use Rs of 0 and 1.059 Ω cm². Within each pair Rsh is infinite or 1915.51 Ω cm². "
        "(b) LSC edge cells connected in parallel, with ERE of 100% and infinite Rsh. "
        "Each gain shows the zero-resistance optimum, the same design with Rs added, "
        "and the optimum with Rs included. Markers indicate maximum power. " + basis)
    return fig, caption, {"Kmap":table, "IV":curves, "MPP":maxima}


if __name__ == "__main__":
    publish(__file__, 11, draw)
