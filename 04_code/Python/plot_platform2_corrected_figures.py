#!/usr/bin/env python3
"""Render QC candidates from corrected result tables without fitting models."""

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
    ax.text(-0.08, 1.035, letter, transform=ax.transAxes, ha="right",
            va="bottom", fontsize=9, fontweight="bold")
    ax.text(0, 1.035, title, transform=ax.transAxes, ha="left",
            va="bottom", fontsize=8.5, fontweight="bold")


def configure():
    plt.rcParams.update({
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
        fig.savefig(output_dir / f"{name}.pdf", facecolor="white")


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
    for y, left, right, label in [(1, 6, 12, "Control records / objects"),
                                  (0, 1, 2, "Series / independent sources")]:
        a.text(0, y + 0.22, label, fontsize=6.7)
        a.plot([left, right], [y, y], color=GREY, lw=1)
        a.scatter([left, right], [y, y], c=[BLUE, GREY], s=26, zorder=3)
        a.text(left, y - 0.15, str(left), ha="center", va="top", color=BLUE)
        a.text(right, y + 0.09, str(right), ha="center", va="bottom", color=GREY)
    a.set(xlim=(0, 13), ylim=(-0.45, 1.8), xlabel="Count")
    a.set_yticks([])
    a.grid(axis="x", alpha=0.25)
    a.spines[["top", "right", "left"]].set_visible(False)
    a.legend(
        handles=[
            Line2D([], [], marker="o", color=GREY, linestyle="", label="Before matching"),
            Line2D([], [], marker="o", color=BLUE, linestyle="", label="After matching"),
        ],
        loc="upper left", frameon=False, fontsize=6.2, markerscale=0.7,
        handletextpad=0.3, borderaxespad=0,
    )

    heading(b, "B", "Reused-control effects")
    b.axis("off")
    metrics = [
        ("Spearman correlation", f"{gene['spearman_logFC']:.2f}"),
        ("Top-ranked overlap", f"{int(gene['top_overlap'])} / {int(gene['top_n'])}"),
        ("Maximum absolute difference", f"{gene['maximum_absolute_logFC_difference']:.2g}"),
    ]
    for index, (label, value) in enumerate(metrics):
        y = 0.88 - index * 0.29
        b.text(0.04, y, label, transform=b.transAxes, va="top", fontsize=6.8)
        b.text(0.04, y - 0.12, value, transform=b.transAxes, va="top",
               fontsize=10, fontweight="bold")
    b.text(0.04, 0.04, "DFS minus NFS", transform=b.transAxes, fontsize=6.8)

    heading(c, "C", "Comparison sensitivity")
    labels = ["All 12, DFU vs DFS", "All 12, DFU vs NFS", "All 12, pooled",
              "Exclude array, DFU vs DFS", "Exclude array, DFU vs NFS", "Exclude array, pooled"]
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
    c.grid(axis="x", alpha=0.25)
    c.set_axisbelow(True)
    c.spines[["top", "right", "left"]].set_visible(False)
    save_figure(fig, output_dir, "Figure3", dpi, final)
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
    a.grid(axis="x", alpha=0.25)
    a.set_axisbelow(True)
    a.spines[["top", "right", "left"]].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(3))

    heading(b, "B", "Effect concordance")
    b.scatter(table["gse80178_logFC"], table["gse134431_primary_logFC"],
              s=2, c=BLUE, alpha=0.15, linewidths=0, rasterized=True)
    b.axhline(0, color=GREY, lw=0.5, ls="--")
    b.axvline(0, color=GREY, lw=0.5, ls="--")
    b.set_xlabel("GSE80178 logFC (DFU − DFS)")
    b.set_ylabel("GSE134431 logFC (DFU − DFS)")
    b.spines[["top", "right"]].set_visible(False)
    b.text(0.03, 0.97, f"Pearson r = {summary['pearson_logFC']:.3f}\n"
           f"Spearman ρ = {summary['spearman_logFC']:.3f}\n"
           f"Same nonzero sign = {summary['same_nonzero_sign_fraction']:.1%}",
           transform=b.transAxes, va="top", fontsize=6.5,
           bbox={"facecolor": "white", "edgecolor": "#DEE3E7", "alpha": 0.95})

    heading(c, "C", "Two-study criterion")
    c.axis("off")
    c.text(0.03, 0.89, f"{int(summary['common_entrez_genes']):,}", transform=c.transAxes,
           fontweight="bold", fontsize=13)
    c.text(0.03, 0.81, "common Entrez genes", transform=c.transAxes)
    c.text(0.03, 0.60, f"{int(summary['robust_cross_study_genes']):,}", transform=c.transAxes,
           fontweight="bold", fontsize=13, color=ORANGE)
    c.text(0.03, 0.52, "met the two-study rule", transform=c.transAxes)
    c.text(0.03, 0.27, "Pathway robustness\nnot estimated", transform=c.transAxes,
           fontsize=7, linespacing=1.3)
    save_figure(fig, output_dir, "Figure4", dpi, final)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reuse", type=Path, required=True)
    parser.add_argument("--primary", type=Path, required=True)
    parser.add_argument("--sensitivity", type=Path, required=True)
    parser.add_argument("--cross-summary", type=Path, required=True)
    parser.add_argument("--cross-table", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--final", action="store_true", help="Also create vector PDFs and 600 dpi PNGs")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=False)
    configure()
    dpi = 600 if args.final else 300
    figure_three(args.reuse, args.primary, args.sensitivity, args.output_dir, dpi, args.final)
    figure_four(args.cross_summary, args.cross_table, args.output_dir, dpi, args.final)


if __name__ == "__main__":
    main()
