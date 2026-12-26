"""Plot the exact file pairs and group counts in Figure 2."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch,FancyBboxPatch
import numpy as np
import pandas as pd
COLORS = {
    "text": "#27323C", "muted": "#66727E", "grid": "#DCE1E5",
    "blue": "#4B7EAF", "blue_light": "#DDEAF6",
    "green": "#5A9B55", "green_light": "#E2F0E0",
    "orange": "#D88931", "orange_light": "#F6E6D2",
    "gray": "#8793A0", "gray_light": "#EEF0F2", "dark": "#44515D",
}


def set_theme() -> None:
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 7.5, "axes.titlesize": 8.5,
        "axes.labelsize": 7.5, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8,
        "legend.fontsize": 6.5, "axes.edgecolor": COLORS["dark"],
        "xtick.major.width": 1.0, "ytick.major.width": 1.0,
        "xtick.minor.width": 1.0, "ytick.minor.width": 1.0,
        "axes.linewidth": 1.0, "axes.labelcolor": COLORS["text"],
        "xtick.color": COLORS["text"], "ytick.color": COLORS["text"],
        "text.color": COLORS["text"], "savefig.facecolor": "white",
        "figure.facecolor": "white", "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def rounded_box(ax, xy, width, height, text, face, edge, fontsize=7.3):
    patch = FancyBboxPatch(
        xy, width, height, boxstyle="round,pad=0.012,rounding_size=0.025",
        linewidth=1.0, edgecolor=edge, facecolor=face, transform=ax.transAxes,
    )
    ax.add_patch(patch)
    ax.text(xy[0] + width / 2, xy[1] + height / 2, text, transform=ax.transAxes,
            ha="center", va="center", fontsize=fontsize, fontweight="bold",
            linespacing=1.15)

def header(ax,tag,title):
    x=0.08 if tag=="C" else 0
    gap=2/25.4*72/(ax.get_position().width*180/25.4*72)
    for xx,t,ha in [(x-gap,tag.lower(),"right"),(x,title,"left")]:
        ax.text(xx,1.075,t,ha=ha,va="baseline",weight="bold",fontsize=8.5,transform=ax.transAxes)

def draw(out):
    out.mkdir(exist_ok=True,parents=True)
    set_theme()
    files=pd.read_csv(Path(__file__).resolve().parents[1]/"data"/"array_files.csv")
    pairs=files.query("series=='GSE68183'").merge(files.query("series=='GSE80178'"),on=["sha256","bytes_uncompressed"],validate="one_to_one",suffixes=("_a","_b"))
    pairs=pairs.rename(columns={"gsm_a":"gse68183_gsm","gsm_b":"gse80178_gsm","group_a":"gse68183_group"})
    assert len(files)==18 and files.sha256.nunique()==12 and len(pairs)==6
    strata=files.query("series=='GSE80178'").group.value_counts()
    assert strata.to_dict()==dict(DFU=6,DFS=3,NFS=3)
    fig = plt.figure(figsize=(180 / 25.4, 105 / 25.4), dpi=300)
    gs = fig.add_gridspec(
        1, 3, width_ratios=[1.42, 0.95, 0.82],
        left=0.065, right=0.985, top=0.80, bottom=0.14, wspace=0.54,
    )
    axes = [fig.add_subplot(gs[0, i]) for i in range(3)]
    headers = [
        header(axes[0], "A", "Identical control files"),
        header(axes[1], "B", "GSE80178 strata"),
        header(axes[2], "C", "Records and arrays"),
    ]

    ax = axes[0]
    y = np.arange(len(pairs))[::-1]
    group_colors = [COLORS["blue"] if "DFS" in group else COLORS["green"] for group in pairs["gse68183_group"]]
    for idx, (_, row) in enumerate(pairs.iterrows()):
        yy = y[idx]
        ax.plot([0.25, 0.75], [yy, yy], color=group_colors[idx], lw=1.25, solid_capstyle="round")
        ax.scatter([0.25, 0.75], [yy, yy], s=14, color=group_colors[idx], zorder=3)
        ax.text(0.22, yy, row["gse68183_gsm"], ha="right", va="center", fontsize=6.3)
        ax.text(0.78, yy, row["gse80178_gsm"], ha="left", va="center", fontsize=6.3)
    ax.text(0.22, y.max() + 0.72, "GSE68183", ha="right", va="bottom", fontsize=7.0, fontweight="bold")
    ax.text(0.78, y.max() + 0.72, "GSE80178", ha="left", va="bottom", fontsize=7.0, fontweight="bold")
    handles = [
        Patch(facecolor=COLORS["blue"], label="Diabetic intact foot"),
        Patch(facecolor=COLORS["green"], label="Nondiabetic intact foot"),
    ]
    ax.legend(handles=handles, frameon=False, loc="lower center", ncol=1, bbox_to_anchor=(0.5, -0.07), handlelength=1.0, handletextpad=0.5)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-1.05, y.max() + 1.05)
    ax.axis("off")

    ax = axes[1]
    groups = ["DFU", "Diabetic\nintact foot", "Nondiabetic\nintact foot"]
    values = [strata[k] for k in ["DFU","DFS","NFS"]]
    colors = [COLORS["orange"], COLORS["blue"], COLORS["green"]]
    yy = np.arange(3)[::-1]
    ax.barh(yy, values, color=colors, height=0.56)
    for yi, value in zip(yy, values):
        ax.text(value + 0.12, yi, str(value), va="center", fontsize=7.1, fontweight="bold")
    ax.set_yticks(yy, groups)
    ax.set_xlim(0, 6.8)
    ax.set_xlabel("Arrays")
    ax.grid(axis="x", color=COLORS["grid"], lw=1.0)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=3)

    ax = axes[2]
    ax.axis("off")
    rounded_box(ax, (0.08, 0.755), 0.84, 0.17, "18 accessions", COLORS["gray_light"], COLORS["gray"], 7.6)
    ax.annotate("", xy=(0.5, 0.595), xytext=(0.5, 0.74), xycoords="axes fraction", arrowprops=dict(arrowstyle="-|>", color=COLORS["dark"], lw=1.0))
    rounded_box(ax, (0.08, 0.39), 0.84, 0.19, "12 distinct\narrays", COLORS["blue_light"], COLORS["blue"], 7.6)
    ax.text(0.5, 0.23, "Six pairs had identical\ndecompressed files.", ha="center", va="center", transform=ax.transAxes, fontsize=6.4)
    ax.text(0.5, 0.06, "A shared file cannot\nidentify a donor.", ha="center", va="bottom", transform=ax.transAxes, fontsize=6.1, color=COLORS["muted"])


    fig.savefig(out/"Figure_2.pdf",dpi=600)
    fig.savefig(out/"Figure_2.png",dpi=600)
    plt.close(fig)
if __name__=="__main__":draw(Path(sys.argv[1]))
