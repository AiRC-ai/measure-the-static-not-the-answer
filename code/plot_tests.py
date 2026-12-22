"""Build the manuscript figure from the repeated simulation results."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

root=Path(__file__).resolve().parents[1]
with (root/"results"/"repeated_trials.csv").open(encoding="utf-8") as f:
    data=list(csv.DictReader(f))
ink="#152c3d"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"text.color":ink,
                     "axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink})
fig,axes=plt.subplots(1,2,figsize=(7.8,3.16),sharey=True)
for ax,mode,title in zip(axes,("ideal","mismatch"),("One preparation","Setting-dependent sources")):
    rows=[r for r in data if r["case"]==mode]
    x=[int(r["n_per_axis"]) for r in rows]
    ax.set_xscale("log")
    ax.set_title(title,fontsize=11.5,fontweight=600,loc="left",pad=6)
    ax.set_ylim(-.055,1.065)
    ax.set_xlim(760,66000)
    ax.minorticks_off()
    ax.set_xticks(list(x),[str(int(r["n_per_axis"])//1000)+"k" for r in rows])
    ax.set_yticks([0,.25,.50,.75,1])
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.tick_params(axis="both",length=0,pad=4)
    ax.spines[:].set_visible(False)
    ax.grid(axis="y",color="#d5e1e5",linewidth=.8)
    for col,clr,m,ls,lab in (("raw_fraction","#a34121","s","--","Raw sum above one"),
                              ("lower_fraction","#006667","o","-","Lower confidence limit above one")):
        ax.plot(x,[float(r[col]) for r in rows],marker=m,markersize=8 if m=="s" else 5.9,markeredgecolor="white",
                color=clr,ls=ls,lw=1.8,markeredgewidth=.7,label=lab)
fig.subplots_adjust(left=.083,right=.99,top=.87,bottom=.318,wspace=.14)
fig.text(.53,.142,"Trials per setting",ha="center",fontsize=10.5)
fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",ncol=2,fontsize=10.4,frameon=False,
           handlelength=2.3,borderaxespad=.35,columnspacing=1.6)
fig.savefig(root/"results"/"finite_samples.png",dpi=320,facecolor="white")
