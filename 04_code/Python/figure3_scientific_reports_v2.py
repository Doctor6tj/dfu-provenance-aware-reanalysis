#!/usr/bin/env python3
"""Render Scientific Reports v2.0 Figure 3 from accepted public M04 objects."""

from __future__ import annotations

from pathlib import Path
import uuid

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch
import numpy as np
import pandas as pd
from PIL import Image


WIDTH_MM = 180.0
HEIGHT_MM = 100.0
FINAL_DPI = 600
COLORS = {
    "text": "#27323C",
    "muted": "#66727E",
    "line": "#7A858F",
    "grid": "#DEE3E7",
    "blue": "#4B7EAF",
    "orange": "#D88931",
    "gray": "#8A949D",
    "gray_light": "#F5F7F8",
}


def _configure() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.labelsize": 7.5,
            "xtick.labelsize": 7.0,
            "ytick.labelsize": 7.0,
            "axes.edgecolor": COLORS["text"],
            "axes.labelcolor": COLORS["text"],
            "xtick.color": COLORS["text"],
            "ytick.color": COLORS["text"],
            "text.color": COLORS["text"],
            "axes.linewidth": 0.7,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def _metric_card(ax, x, y, w, h, label, value):
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.012,rounding_size=0.018",
        linewidth=0.70,
        edgecolor=COLORS["line"],
        facecolor=COLORS["gray_light"],
        transform=ax.transAxes,
        clip_on=False,
    )
    ax.add_patch(patch)
    ax.text(
        x + 0.045,
        y + h - 0.055,
        label,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.7,
        color=COLORS["muted"],
    )
    ax.text(
        x + 0.045,
        y + 0.050,
        value,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=9.2,
        fontweight="bold",
        color=COLORS["text"],
    )
    return patch


def _panel_header(
    ax,
    tag: str,
    title: str,
    baseline_y_axes: float,
    *,
    body_artists=None,
) -> None:
    figure = ax.figure
    figure.canvas.draw()
    dpi = float(figure.dpi)
    if body_artists:
        renderer = figure.canvas.get_renderer()
        body_left_px = min(
            float(artist.get_window_extent(renderer=renderer).x0)
            for artist in body_artists
            if artist.get_visible()
        )
    else:
        body_left_px = float(ax.bbox.x0)
    title_x_axes = float(ax.transAxes.inverted().transform((body_left_px, 0))[0])
    tag_right_px = body_left_px - 2.0 / 25.4 * dpi
    tag_x_axes = float(ax.transAxes.inverted().transform((tag_right_px, 0))[0])
    common = {
        "transform": ax.transAxes,
        "va": "baseline",
        "clip_on": False,
        "family": "Arial",
        "fontweight": "bold",
    }
    ax.text(tag_x_axes, baseline_y_axes, tag, ha="right", fontsize=9.0, **common)
    ax.text(title_x_axes, baseline_y_axes, title, ha="left", fontsize=8.5, **common)
    figure.canvas.draw()


def read_figure3_sources(repository_root: Path):
    source_dir = (
        repository_root
        / "06_locked_results/modules/M04_NAIVE_VS_AWARE_SENSITIVITY/v1/accepted_candidate"
    )
    reuse = pd.read_csv(source_dir / "M04_reuse_axis_summary.csv")
    interpretation = pd.read_csv(source_dir / "M04_axis_interpretation_summary.csv")
    all12 = pd.read_csv(
        source_dir / "M04_gene_comparator_classification_ALL12_PRIMARY.tsv.gz",
        sep="\t",
    )
    n11 = pd.read_csv(
        source_dir / "M04_gene_comparator_classification_N11_EXCLUDE_GSM2114233_SENSITIVITY.tsv.gz",
        sep="\t",
    )
    gene = reuse.loc[reuse["analysis_level"].eq("GENE")]
    if len(gene) != 1:
        raise RuntimeError("Expected exactly one gene-level reuse summary row")
    row = gene.iloc[0]
    counts = [
        int((all12["DFU_vs_NFS_adj_P_Val"] < 0.05).sum()),
        int((all12["naive_adj_P_Val"] < 0.05).sum()),
        int((n11["DFU_vs_NFS_adj_P_Val"] < 0.05).sum()),
        int((n11["naive_adj_P_Val"] < 0.05).sum()),
    ]
    observed = {
        "counts": [
            int(row["naive_accession_rows"]),
            int(row["provenance_aware_unique_objects"]),
            int(row["naive_independent_study_count"]),
            int(row["provenance_aware_independent_study_count"]),
        ],
        "equality": [
            float(row["spearman_logFC"]),
            int(row["top_n"]),
            int(row["top_overlap"]),
            float(row["maximum_absolute_logFC_difference"]),
        ],
        "sensitivity": counts,
    }
    expected = {
        "counts": [12, 6, 2, 1],
        "equality": [1.0, 500, 500, 0.0],
        "sensitivity": [0, 0, 1, 9],
    }
    if observed != expected:
        raise RuntimeError(f"Figure 3 source values differ from the documented release: {observed}")
    if not interpretation["robust_claim_eligible"].astype(str).str.upper().eq("FALSE").all():
        raise RuntimeError("Figure 3 interpretation boundary differs from the documented release")
    return row, counts


def build_figure3(row, values):
    _configure()
    canvas_w = round(WIDTH_MM / 25.4 * FINAL_DPI)
    canvas_h = round(HEIGHT_MM / 25.4 * FINAL_DPI)
    fig = plt.figure(
        figsize=(canvas_w / FINAL_DPI, canvas_h / FINAL_DPI),
        dpi=FINAL_DPI,
    )
    ax_a = fig.add_axes([0.090, 0.220, 0.245, 0.7085])
    ax_b = fig.add_axes([0.390, 0.100, 0.235, 0.815])
    ax_c = fig.add_axes([0.695, 0.160, 0.285, 0.7685])

    categories = [
        "Control records / objects",
        "Dataset labels / independent studies",
    ]
    naive = [
        int(row["naive_accession_rows"]),
        int(row["naive_independent_study_count"]),
    ]
    aware = [
        int(row["provenance_aware_unique_objects"]),
        int(row["provenance_aware_independent_study_count"]),
    ]
    y = np.array([1.20, 0.25])
    for yy, left, right, category in zip(y, aware, naive, categories):
        ax_a.text(
            0.10,
            yy + 0.33,
            category,
            ha="left",
            va="bottom",
            fontsize=6.8,
            color=COLORS["text"],
        )
        ax_a.plot([left, right], [yy, yy], color=COLORS["line"], lw=1.1, zorder=1)
        ax_a.scatter(
            right,
            yy,
            s=31,
            color=COLORS["gray"],
            edgecolor="white",
            linewidth=0.5,
            zorder=3,
        )
        ax_a.scatter(
            left,
            yy,
            s=34,
            color=COLORS["blue"],
            edgecolor="white",
            linewidth=0.5,
            zorder=4,
        )
        ax_a.text(
            right,
            yy + 0.16,
            str(right),
            ha="center",
            va="bottom",
            fontsize=7.2,
            fontweight="bold",
            color=COLORS["gray"],
        )
        ax_a.text(
            left,
            yy - 0.17,
            str(left),
            ha="center",
            va="top",
            fontsize=7.2,
            fontweight="bold",
            color=COLORS["blue"],
        )
    ax_a.set_yticks([])
    ax_a.set_xlim(0, 13.2)
    ax_a.set_ylim(-0.35, 2.25)
    ax_a.set_xticks([0, 3, 6, 9, 12])
    ax_a.set_xlabel("Count")
    ax_a.grid(axis="x", color=COLORS["grid"], lw=0.45)
    ax_a.set_axisbelow(True)
    ax_a.spines[["top", "right", "left"]].set_visible(False)
    ax_a.tick_params(axis="y", length=0)
    ax_a.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor=COLORS["gray"],
                markeredgecolor="white",
                markersize=5.5,
                label="Naive",
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor=COLORS["blue"],
                markeredgecolor="white",
                markersize=5.5,
                label="Provenance-aware",
            ),
        ],
        frameon=False,
        loc="upper right",
        ncol=1,
        borderaxespad=0.1,
        handletextpad=0.35,
        labelspacing=0.25,
        fontsize=6.5,
    )

    ax_b.set_xlim(0, 1)
    ax_b.set_ylim(0, 1)
    ax_b.axis("off")
    b_cards = [
        _metric_card(ax_b, 0.045, 0.800, 0.91, 0.205, "Spearman logFC", "1.00"),
        _metric_card(ax_b, 0.045, 0.525, 0.91, 0.205, "Top-500 overlap", "500 / 500"),
        _metric_card(ax_b, 0.045, 0.250, 0.91, 0.205, "Maximum |delta logFC|", "0.00"),
    ]
    ax_b.text(
        0.033,
        0.205,
        "Interpretation: expected under exact reuse;\nnot external validation.",
        transform=ax_b.transAxes,
        ha="left",
        va="top",
        fontsize=6.6,
        color=COLORS["muted"],
        linespacing=1.14,
    )

    profiles = ["All-12 primary", "All-12 pooled", "n=11 DFU vs NFS", "n=11 pooled"]
    roles = ["PRIMARY", "SENSITIVITY", "SENSITIVITY", "SENSITIVITY"]
    yy = np.array([3.05, 2.05, 1.05, 0.05])
    colors = [COLORS["blue"] if role == "PRIMARY" else COLORS["orange"] for role in roles]
    ax_c.barh(yy, values, height=0.42, color=colors, zorder=2)
    for ypos, value, color, profile in zip(yy, values, colors, profiles):
        ax_c.text(
            0.18,
            ypos + 0.27,
            profile,
            va="bottom",
            ha="left",
            fontsize=6.65,
            color=COLORS["text"],
        )
        if value == 0:
            ax_c.scatter(
                0,
                ypos,
                s=29,
                color=color,
                edgecolor="white",
                linewidth=0.55,
                zorder=4,
                clip_on=False,
            )
            ax_c.text(
                0.25,
                ypos,
                "0",
                va="center",
                ha="left",
                fontsize=7.2,
                fontweight="bold",
                color=color,
            )
        elif value >= 6:
            ax_c.text(
                value - 0.20,
                ypos,
                str(value),
                va="center",
                ha="right",
                fontsize=7.2,
                fontweight="bold",
                color="white",
            )
        else:
            ax_c.text(
                value + 0.20,
                ypos,
                str(value),
                va="center",
                ha="left",
                fontsize=7.2,
                fontweight="bold",
                color=color,
            )
    ax_c.set_yticks([])
    ax_c.set_xlim(0, 10)
    ax_c.set_ylim(-1.00, 4.25)
    ax_c.set_xticks([0, 5, 10])
    ax_c.set_xlabel("Genes with BH FDR < 0.05")
    ax_c.grid(axis="x", color=COLORS["grid"], lw=0.45)
    ax_c.set_axisbelow(True)
    ax_c.spines[["top", "right", "left"]].set_visible(False)
    ax_c.tick_params(axis="y", length=0)
    ax_c.legend(
        handles=[
            Patch(facecolor=COLORS["blue"], label="Primary"),
            Patch(facecolor=COLORS["orange"], label="Sensitivity only"),
        ],
        frameon=False,
        loc="upper right",
        ncol=1,
        borderaxespad=0.05,
        handlelength=1.0,
        handletextpad=0.45,
        labelspacing=0.25,
        fontsize=6.4,
    )
    ax_c.text(
        0.00,
        0.125,
        "Set relation: 1-gene set is included in pooled\n9-gene set (union = 9).",
        transform=ax_c.transAxes,
        ha="left",
        va="top",
        fontsize=6.6,
        color=COLORS["muted"],
        linespacing=1.14,
    )

    _panel_header(ax_a, "A", "Counting changes", 1.0442131)
    _panel_header(
        ax_b,
        "B",
        "Duplicate-profile equality",
        1.055,
        body_artists=b_cards,
    )
    _panel_header(ax_c, "C", "Sensitivity-only signals", 1.0407612)
    return fig


def render_figure3(repository_root: Path, output_dir: Path) -> list[Path]:
    png_path = output_dir / "Figure_3_Provenance_and_Sensitivity_v2.0_600dpi.png"
    pdf_path = output_dir / "Figure_3_Provenance_and_Sensitivity_v2.0.pdf"
    for path in (png_path, pdf_path):
        if path.exists():
            raise FileExistsError(f"Output already exists: {path}")

    row, values = read_figure3_sources(repository_root)
    fig = build_figure3(row, values)
    expected_pixels = (
        round(WIDTH_MM / 25.4 * FINAL_DPI),
        round(HEIGHT_MM / 25.4 * FINAL_DPI),
    )
    fig.set_size_inches(
        expected_pixels[0] / FINAL_DPI,
        expected_pixels[1] / FINAL_DPI,
        forward=True,
    )
    temporary_png = output_dir / f".{png_path.stem}.{uuid.uuid4().hex}.png"
    try:
        fig.savefig(
            temporary_png,
            format="png",
            dpi=FINAL_DPI,
            bbox_inches=None,
            pad_inches=0,
            facecolor="white",
            transparent=False,
        )
        with Image.open(temporary_png) as source:
            if source.size != expected_pixels:
                raise RuntimeError(f"Unexpected Figure 3 pixel dimensions: {source.size}")
            source.convert("RGB").save(
                png_path,
                format="PNG",
                dpi=(FINAL_DPI, FINAL_DPI),
                optimize=True,
            )
    finally:
        if temporary_png.exists():
            temporary_png.unlink()

    fig.set_size_inches(WIDTH_MM / 25.4, HEIGHT_MM / 25.4, forward=True)
    fig.savefig(
        pdf_path,
        format="pdf",
        bbox_inches=None,
        pad_inches=0,
        facecolor="white",
        transparent=False,
    )
    plt.close(fig)
    return [png_path, pdf_path]
