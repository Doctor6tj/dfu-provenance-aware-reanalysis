#!/usr/bin/env python3
"""Render Figures 3 and 4 from the study tables."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import pandas as pd

BLUE = "#4B7EAF"
ORANGE = "#D88931"
GREY = "#7A858F"
TEXT = "#27323C"


def heading(ax, letter, title):
    ax.text(-0.08, 1.035, letter.lower(), transform=ax.transAxes, ha="right",
            va="bottom", fontsize=8.5, fontweight="bold")
    ax.text(0, 1.035, title, transform=ax.transAxes, ha="left",
            va="bottom", fontsize=8.5, fontweight="bold")


def configure():
    plt.rcParams.update({
        "xtick.major.width": 1.0, "ytick.major.width": 1.0,
        "xtick.minor.width": 1.0, "ytick.minor.width": 1.0,
        "axes.linewidth": 1.0,
        "font.family": "Arial",
        "font.size": 7,
        "axes.labelsize": 7.5,
        "axes.labelpad": 6,
        "xtick.major.pad": 3,
        "ytick.major.pad": 3,
        "text.color": TEXT,
        "axes.labelcolor": TEXT,
        "axes.edgecolor": TEXT,
        "pdf.fonttype": 42,
    })


def save_figure(fig, output_dir, name, dpi, final):
    fig.savefig(output_dir / f"{name}.png", dpi=dpi, facecolor="white")
    if final:
        fig.savefig(output_dir / f"{name}.pdf", dpi=dpi, facecolor="white")


def figure_three(reuse_file, primary_file, sensitivity_file, output_dir, dpi, final):
    reuse = pd.read_csv(reuse_file)
    gene = reuse.loc[reuse["analysis_level"].eq("GENE")].iloc[0]
    source = [json.loads(path.read_text(encoding="utf-8")) for path in (primary_file, sensitivity_file)]
    counts = [
        source[0]["gene_level_counts"]["DFU_vs_DFS"]["bh_fdr_lt_0_05"],
        source[0]["gene_level_counts"]["DFU_vs_NFS"]["bh_fdr_lt_0_05"],
        source[0]["gene_level_counts"]["DFU_vs_FS_NAIVE"]["bh_fdr_lt_0_05"],
        source[1]["gene_level_counts"]["DFU_vs_DFS"]["bh_fdr_lt_0_05"],
        source[1]["gene_level_counts"]["DFU_vs_NFS"]["bh_fdr_lt_0_05"],
        source[1]["gene_level_counts"]["DFU_vs_FS_NAIVE"]["bh_fdr_lt_0_05"],
    ]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(180 / 25.4, 100 / 25.4),
                                  gridspec_kw={"width_ratios": [1, 0.9, 1.05]})
    fig.subplots_adjust(left=0.075, right=0.985, top=0.87, bottom=0.16, wspace=0.47)
    heading(a, "A", "Counting shared controls")
    files = pd.read_csv(reuse_file.parent / "array_files.csv")
    controls = files[files.group.isin(["DFS", "NFS"])]
    n_records, n_distinct = len(controls), controls.sha256.nunique()
    assert n_records == 12 and n_distinct == 6
    a.barh([1, 0], [n_records, n_distinct], color=[GREY, BLUE], height=.18)
    for y, value, label in [(1, n_records, "Control accessions"), (0, n_distinct, "Distinct control files")]:
        a.text(0, y+.12, label, fontsize=6.7, va="bottom")
        a.text(value+.26, y, str(value), fontsize=6.8, va="center")
    a.set(xlim=(0, 14), ylim=(-.32, 1.20), xlabel="Count")
    a.set_xticks([0, 3, 6, 9, 12])
    a.set_yticks([])
    a.grid(axis="x", alpha=0.25,linewidth=1.0)
    a.set_axisbelow(True)
    a.spines[["top", "right", "left"]].set_visible(False)

    heading(b, "B", "Reused-control effects")
    b.axis("off")
    metrics = [
        ("Spearman correlation", f"{gene['spearman_logFC']:.2f}"),
        ("Top-ranked overlap", f"{int(gene['top_overlap'])} / {int(gene['top_n'])}"),
        ("Maximum absolute difference", f"{gene['maximum_absolute_logFC_difference']:.2g}"),
    ]
    for index, (label, value) in enumerate(metrics):
        y = 0.98 - index * 0.32
        b.text(0.04, y, label, transform=b.transAxes, va="top", fontsize=6.8)
        b.text(0.04, y - 0.12, value, transform=b.transAxes, va="top",
               fontsize=10, fontweight="bold")
    b.text(0.04, 0.04, "DFS minus NFS", transform=b.transAxes, fontsize=6.8)

    heading(c, "C", "Comparison sensitivity")
    labels = ["All 12, DFU vs DFS", "All 12, DFU vs NFS", "All 12, pooled",
              "−GSM2114233, DFU vs DFS", "−GSM2114233, DFU vs NFS", "−GSM2114233, pooled"]
    positions = list(range(5, -1, -1))
    c.barh(positions, counts, color=[BLUE, BLUE, ORANGE, BLUE, BLUE, ORANGE], height=0.38)
    c.set_yticks([])
    c.set_ylim(-0.4, 5.55)
    c.set_xlabel("Genes with BH FDR < 0.05")
    c.xaxis.set_major_locator(MaxNLocator(4))
    c.set_xlim(0, max(counts) * 1.24)
    for y, value, label in zip(positions, counts, labels):
        c.text(0, y + 0.22, label, va="bottom", ha="left", fontsize=6.4)
        c.text(value + max(counts) * 0.025, y, f"{value:,}", va="center", fontsize=6.6)
    c.grid(axis="x", alpha=0.25,linewidth=1.0)
    c.set_axisbelow(True)
    c.spines[["top", "right", "left"]].set_visible(False)
    save_figure(fig, output_dir, "Figure_3", dpi, final)
    plt.close(fig)


def figure_four(summary_file, table_file, output_dir, dpi, final):
    summary = dict(pd.read_csv(summary_file).values.tolist())
    table = pd.read_csv(table_file)
    if len(table) != int(summary["common_entrez_genes"]):
        raise ValueError("Summary and gene table are inconsistent")
    values = [int(summary["gse80178_primary_BH_FDR_lt_0_05"]),
              int(summary["gse134431_primary_BH_FDR_lt_0_05"])]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(180 / 25.4, 105 / 25.4),
                                  gridspec_kw={"width_ratios": [0.85, 1.15, 0.9]})
    fig.subplots_adjust(left=0.11, right=0.98, top=0.86, bottom=0.17, wspace=0.50)
    heading(a, "A", "Significant genes")
    a.barh([1, 0], values, color=[BLUE, ORANGE], height=0.5)
    a.set_yticks([1, 0], ["GSE80178", "GSE134431"])
    a.set_xlabel("Genes with BH FDR < 0.05")
    a.set_xlim(0, max(values) * 1.32)
    for y, value in zip([1, 0], values):
        a.text(value + max(values) * 0.03, y, f"{value:,}", va="center", fontsize=7)
    a.grid(axis="x", alpha=0.25,linewidth=1.0)
    a.set_axisbelow(True)
    a.spines[["top", "right", "left"]].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(3))

    heading(b, "B", "Effect concordance")
    b.scatter(table["gse80178_logFC"], table["gse134431_primary_logFC"],
              s=2, c=BLUE, alpha=0.15, linewidths=0, rasterized=True)
    b.axhline(0, color=GREY, lw=1.0, ls="--")
    b.axvline(0, color=GREY, lw=1.0, ls="--")
    b.set_xlabel("Array mean log$_{2}$ expression, DFU − DFS")
    b.set_ylabel("RNA mean log$_{2}$(RPKM + 1), DFU − DFS")
    b.spines[["top", "right"]].set_visible(False)
    # All summary text is outside the scatter axes. Counts come from the actual indicator columns.
    both = table.gse80178_BH_FDR_lt_0_05 & table.gse134431_primary_BH_FDR_lt_0_05
    agreement = table.meets_numerical_criteria
    rows = [(len(table), "shared genes", TEXT),
            (int(both.sum()), "significant in both", TEXT),
            (int(agreement.sum()), "concordant direction", ORANGE),
            (int((agreement & table.gse134431_sensitivity_BH_FDR_lt_0_05).sum()),
             "also significant after\nRNA exclusions", TEXT)]
    assert rows[2][0] == int(summary["genes_meeting_numerical_criteria"])
    heading(c, "C", "Shared genes")
    c.axis("off")
    for i, (number, label, colour) in enumerate(rows):
        height = 0.985 - i * 0.17
        c.text(0, height, f"{number:,}", transform=c.transAxes, va="top", fontweight="bold",
               fontsize=10.3, color=colour)
        c.text(0, height - 0.071, label, transform=c.transAxes, va="top", fontsize=7.2)
    c.plot([0, 0.98], [0.265, 0.265], color="#A6B4BE", lw=1.0, transform=c.transAxes)
    c.text(0, 0.225, f"Pearson r = {summary['pearson_logFC']:.3f}\n"
           f"Spearman ρ = {summary['spearman_logFC']:.3f}\n"
           f"Sign match (nonzero): {summary['same_nonzero_sign_fraction']:.1%}",
           transform=c.transAxes, va="top", fontsize=7, linespacing=1.36)
    save_figure(fig, output_dir, "Figure_4", dpi, final)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("directory",type=Path)
    out=p.parse_args().directory
    out.mkdir(parents=True,exist_ok=True)
    home=Path(__file__).resolve().parents[1]
    d=home/"data"
    configure()
    figure_three(d/"reuse.csv",d/"primary.json",d/"sensitivity.json",out,600,True)
    figure_four(d/"cross_summary.csv",home/"supplementary_tables/Table_S5.csv.gz",out,600,True)



