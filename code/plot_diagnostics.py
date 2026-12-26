"""Bulk diagnostic figure from the summaries in Supplementary Table S5."""
from pathlib import Path
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from plot_comparisons import configure, BLUE, ORANGE, TEXT, save_figure

configure()
home=Path(__file__).resolve().parents[1]
dest=Path(sys.argv[1])
dest.mkdir(parents=True,exist_ok=True)
def read(name):
    return pd.read_csv(home/"supplementary_tables"/("Table_S5_"+name+".csv"))
s=read("Sample_distributions")
v=read("Residual_variance")
palette={"DFU":ORANGE,"DFS":BLUE,"NFS":"#498A7F"}
fig,axes=plt.subplots(2,2,figsize=(180/25.4,144/25.4))
fig.subplots_adjust(left=.109, right=.98, top=.90, bottom=.147, wspace=.34, hspace=.56)
fig.legend(handles=[Line2D([],[],color=m,linewidth=5,label=g) for g,m in palette.items()],
           loc="upper center",bbox_to_anchor=(.53,1.001),ncol=3,frameon=False,handlelength=1.25)
def decorate(ax,letter,title):
    ax.spines[["right","top"]].set_visible(False)
    ax.grid(axis="y",alpha=.18,lw=1)
    ax.set_axisbelow(True)
    ax.text(-.10,1.05,letter,transform=ax.transAxes,fontweight="bold",fontsize=9,ha="right")
    ax.text(0,1.05,title,transform=ax.transAxes,fontweight="bold",fontsize=8.5)
    ax.tick_params(length=3,pad=3)
for col,(study,platform,ngenes) in enumerate([("GSE80178","Array",26015),("GSE134431","RNA",26107)]):
    b=s[s.series==study].copy()
    b["order"]=b.group.map({"DFU":0,"DFS":1,"NFS":2})
    b=b.sort_values(["order","gsm"])
    ax=axes[0,col]
    decorate(ax,"ab"[col],study+" sample distributions")
    for i,row in enumerate(b.itertuples()):
        ax.plot([i,i],[row.q25,row.q75],lw=5.2,color=palette[row.group],solid_capstyle="butt")
        ax.plot(i,row.median,"o",mfc="white",mec=TEXT,ms=3.3,mew=1)
    ax.set_xlim(-.68,len(b)-.32)
    ax.set_xticks(range(len(b)),[str(g)[-3:] for g in b.gsm],fontsize=6.6,rotation=90)
    prefix=b.gsm.iloc[0][:-3]
    assert all(k.startswith(prefix) for k in b.gsm)
    ax.set_xlabel("Last three digits of "+prefix+"xxx",labelpad=5)
    ax.set_ylabel("RMA log$_{2}$ expression" if col==0 else "log$_{2}$(RPKM + 1)")
    ax.set_ylim((4.65,8.15) if col==0 else (-.12,max(b.q75)*1.12))
    d=v[v.series==study]
    assert d.genes.sum()==ngenes
    d=d[d["median"]>0]
    ax=axes[1,col]
    decorate(ax,"cd"[col],platform+" residual variance")
    if col:
        ax.set_yscale("log")
        ax.set_ylim(0.00007,1.75)
        ax.set_yticks([.0001,.001,.01,.1,1],["0.0001","0.001","0.01","0.1","1"])
    else:ax.set_ylim(0,.7)
    ax.errorbar(range(len(d)),d["median"],yerr=[d["median"]-d.q25,d.q75-d["median"]],
                fmt="o",color="#254F69",ms=4,elinewidth=1,capsize=2.6,capthick=1)
    ax.set_ylabel("Residual variance")
    labels=d.interval.str.replace("<=","≤",regex=False)
    ax.set_xticks(range(len(d)),labels,rotation=43,ha="right",fontsize=6.9)
    ax.set_xlim(-.6,len(d)-.4)
    ax.xaxis.set_label_coords(.5,-.313)
    ax.set_xlabel("Mean RMA log$_{2}$ expression" if not col else "Mean log$_{2}$(RPKM + 1)",labelpad=5)
save_figure(fig,dest,"FigureS2",600,True)
plt.close(fig)


