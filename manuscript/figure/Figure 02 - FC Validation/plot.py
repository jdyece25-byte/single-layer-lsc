"""Full-fit loss by source entry and median out-of-fold loss by repeat."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cbook import boxplot_stats
import numpy as np

HERE = Path(__file__).resolve().parent
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from output import arguments
OUT = arguments(__file__).out
N = 100
orders = range(1, 6)
ink='black'
mpl.rcParams.update({'font.family':'Arial','font.size':8,'pdf.fonttype':42,'svg.fonttype':'none',
    'axes.linewidth':.7,'axes.labelsize':8.5,'axes.labelpad':3,'axes.spines.top':False,'axes.spines.right':False,
    'xtick.labelsize':7.5,'ytick.labelsize':7.5,'axes.axisbelow':True,'text.color':ink,'axes.edgecolor':ink,
    'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'axes.unicode_minus':False,
    'xtick.major.width':.65,'ytick.major.width':.65,'xtick.major.size':2.4,'ytick.major.size':2.4,
    'xtick.major.pad':2,'ytick.major.pad':2,'svg.hashsalt':'fc-random-91'})


def draw():
    scores = np.loadtxt(HERE / "scores.csv", delimiter=",", skiprows=1)
    plan = [(0,i) for i in range(1,93) if i != 89] + [(k,i) for k in (5,10) for i in range(1,N+1)]
    np.testing.assert_array_equal(scores[:, :2], plan)
    vals = [-np.log10(scores[scores[:, 0] == fold, 2:].T) for fold in (0,5,10)]
    cv = np.stack(vals[1:])
    if not np.isfinite(np.concatenate(vals, axis=1)).all():
        raise ValueError("Nonfinite score")
    fig=plt.figure(figsize=(7.8,2.68))
    grid=fig.add_gridspec(1,3,left=.128,right=.983,top=.788,bottom=.193,wspace=.45)
    axes=[fig.add_subplot(grid[0,i]) for i in range(3)]
    axes[2].sharey(axes[1])
    axes[2].tick_params(labelleft=False)
    for j,(ax,data) in enumerate(zip(axes,vals)):
        assert data.shape==(5,N if j else 91)
        stats=boxplot_stats(data.T,whis=1.5)
        ax.set_xticks(list(orders));ax.set_xlim(.48,5.52)
        ax.set_xlabel('Number of transition series')
        ax.text(-.012,1.182,'('+chr(97+j)+')',transform=ax.transAxes,fontsize=9,weight='bold',va='bottom')
        ax.text(.555,1.19,['Full fit (100%)','Random 5-fold CV','Random 10-fold CV'][j],transform=ax.transAxes,ha='center',fontsize=8.6,va='bottom')
        ax.text(.555,1.045,'91 spectra' if not j else '100 random partitions',transform=ax.transAxes,ha='center',fontsize=7.5,va='bottom',color=ink)
        ax.grid(axis='y',c='#dedede',lw=.5)
        color=ink
        bx=ax.bxp(stats,positions=list(orders),widths=.36,manage_ticks=False,showfliers=False,
                  medianprops={'color':'black','linewidth':1.15,'zorder':5},
                  boxprops={'color':color,'linewidth':.85},whiskerprops={'color':color,'linewidth':.8},
                  capprops={'color':color,'linewidth':.8})
        for k,s in enumerate(stats):
            tag=f'P{j}-FC{k+1}-'
            for typ in ('boxes','medians'):bx[typ][k].set_gid(tag+typ)
            for t in range(2):bx['whiskers'][2*k+t].set_gid(tag+f'whisker{t}')
        if j==0:
            top=max(s['whishi'] for s in stats)*1.05
            ticks=np.arange(0,1+np.floor(top))
            ax.set_yticks(ticks,['0' if a==0 else '0.'+'9'*int(a) for a in ticks])
            ax.set_ylim(0,top)
    lo,hi=cv.min(),cv.max()
    ticks=np.array([.90,.95,.98,.99,.995,.998,.999,.9995,.9998,.9999])
    pos=-np.log10(1-ticks)
    low=lo-.10;high=hi+.09
    mask=(pos>=low)&(pos<=high)
    axes[1].set_yticks(pos[mask],[str(z) for z in ticks[mask]])
    axes[1].set_ylim(low,high)
    axes[0].set_ylabel("R²")
    axes[1].set_ylabel("Median R²")
    for ext in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"Figure2.{ext}", dpi=600, facecolor="white")
    plt.close(fig)
    (OUT / "Figure2-caption.txt").write_text(CAPTION + "\n", encoding="utf-8")


CAPTION = 'Figure 2. Franck–Condon fits with one to five transition series for 91 distinct NumericalLSC spectra. (a) Full-data scores across entries. (b,c) Random fivefold and tenfold cross-validation within each spectrum, repeated 100 times. Each box summarizes the distribution of median held-out R² across 100 repeats, with one median per repeat over 91 spectra. The same partition was used for all five models in each repeat. Every observation was held out once per repeat. Scores were computed per spectrum from pooled out-of-fold predictions. Boxes show the interquartile range and median on the plotted scale. Outlier markers are omitted. Whiskers extend to the most extreme values within 1.5 interquartile ranges. Panels (b,c) share a vertical range different from (a). R² ticks use −log₁₀(1 − R²) spacing. Fits with unconfirmed convergence were retained. Repeats quantify sensitivity to partitioning within spectra.'

if __name__ == "__main__":
    draw()
