#!/usr/bin/env python3
"""Render Scientific Reports v2.0 Figure 4 from accepted public result objects."""

from __future__ import annotations

from pathlib import Path
import uuid

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import pandas as pd
from PIL import Image


WIDTH_MM = 180.0
HEIGHT_MM = 108.0
FINAL_DPI = 600
COLORS = {
    "text": "#27323C",
    "muted": "#66727E",
    "line": "#6F7C87",
    "grid": "#DEE3E7",
    "blue": "#4B7EAF",
    "blue_light": "#EDF4FB",
    "orange": "#D88931",
    "orange_light": "#F9EBD9",
    "gray_light": "#F7F8F8",
    "boundary": "#7D858D",
    "boundary_light": "#FAFAF9",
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
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def _rounded_card(ax, x, y, w, h, title, body, face, edge, *, dashed=False):
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.012,rounding_size=0.018",
        linewidth=0.75,
        linestyle=(0, (4, 3)) if dashed else "solid",
        edgecolor=edge,
        facecolor=face,
        transform=ax.transAxes,
        clip_on=False,
    )
    ax.add_patch(patch)
    ax.text(
        x + 0.035,
        y + h - 0.045,
        title,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.6,
        fontweight="bold",
    )
    ax.text(
        x + 0.035,
        y + h - 0.105,
        body,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.7,
        linespacing=1.20,
        color=COLORS["text"],
    )
    return patch


def _arrow(ax, start, end):
    return ax.annotate(
        "",
        xy=end,
        xytext=start,
        xycoords=ax.transAxes,
        textcoords=ax.transAxes,
        arrowprops={
            "arrowstyle": "-|>",
            "lw": 0.65,
            "color": COLORS["line"],
            "mutation_scale": 7,
            "shrinkA": 0,
            "shrinkB": 0,
        },
    )


def _panel_header(ax, tag: str, title: str, body_left_axes: float) -> None:
    ax.figure.canvas.draw()
    dpi = float(ax.figure.dpi)
    body_left_px = float(ax.transAxes.transform((body_left_axes, 0))[0])
    tag_right_px = body_left_px - 2.0 / 25.4 * dpi
    tag_x_axes = float(ax.transAxes.inverted().transform((tag_right_px, 0))[0])
    common = {
        "transform": ax.transAxes,
        "va": "baseline",
        "clip_on": False,
        "family": "Arial",
        "fontweight": "bold",
    }
    ax.text(tag_x_axes, 1.055, tag, ha="right", fontsize=9.0, **common)
    ax.text(body_left_axes, 1.055, title, ha="left", fontsize=8.5, **common)


def build_figure4(summary: dict, table: pd.DataFrame):
    _configure()
    canvas_w = round(WIDTH_MM / 25.4 * FINAL_DPI)
    canvas_h = round(HEIGHT_MM / 25.4 * FINAL_DPI)
    fig = plt.figure(figsize=(canvas_w / FINAL_DPI, canvas_h / FINAL_DPI), dpi=FINAL_DPI)
    ax_a = fig.add_axes([0.130, 0.12, 0.170, 0.795])
    ax_b = fig.add_axes([0.365, 0.12, 0.300, 0.795])
    ax_c = fig.add_axes([0.710, 0.12, 0.270, 0.795])

    values = [
        summary["cross_study"]["gse80178_primary_BH_FDR_lt_0_05_in_common_space"],
        summary["cross_study"]["gse134431_primary_BH_FDR_lt_0_05_in_common_space"],
    ]
    bars = ax_a.barh(
        ["GSE80178", "GSE134431"],
        values,
        height=0.46,
        color=[COLORS["muted"], COLORS["blue"]],
    )
    ax_a.set_xlim(0, 4200)
    ax_a.set_ylim(-0.75, 1.65)
    ax_a.set_xlabel("Genes with BH FDR < 0.05")
    ax_a.set_xticks([0, 2000, 4000])
    ax_a.grid(axis="x", color=COLORS["grid"], lw=0.45)
    ax_a.set_axisbelow(True)
    ax_a.spines[["top", "right", "left"]].set_visible(False)
    ax_a.tick_params(axis="y", length=0, pad=5)
    ax_a.text(55, 0, "0", va="center", ha="left", fontsize=7.4, fontweight="bold", color=COLORS["muted"])
    ax_a.text(3715, 1, "3,828", va="center", ha="right", fontsize=7.4, fontweight="bold", color="white")
    ax_a.text(0.00, 0.965, "Common space: 17,986 genes", transform=ax_a.transAxes, va="top", fontsize=7.2, color=COLORS["muted"])
    ax_a.text(0.00, 0.045, "GSE134431 full mapped-gene\nuniverse: 4,976", transform=ax_a.transAxes, va="bottom", fontsize=6.5, color=COLORS["muted"], linespacing=1.16)

    scatter = ax_b.scatter(
        table["gse80178_logFC"],
        table["gse134431_primary_logFC"],
        s=2.0,
        c=COLORS["blue"],
        alpha=0.18,
        linewidths=0,
        rasterized=True,
    )
    ax_b.axhline(0, color=COLORS["line"], lw=0.55, ls=(0, (3, 2)))
    ax_b.axvline(0, color=COLORS["line"], lw=0.55, ls=(0, (3, 2)))
    ax_b.set_xlabel("GSE80178 logFC (DFU - DFS)")
    ax_b.set_ylabel("GSE134431 logFC (DFU - DFS)")
    ax_b.spines[["top", "right"]].set_visible(False)
    ax_b.text(
        0.03,
        0.97,
        "17,986 common Entrez genes\nPearson r = -0.012; Spearman rho = -0.011\nSame nonzero direction: 46.0%",
        transform=ax_b.transAxes,
        va="top",
        ha="left",
        fontsize=6.4,
        linespacing=1.18,
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "white", "edgecolor": COLORS["grid"], "linewidth": 0.6, "alpha": 0.94},
    )

    ax_c.set_xlim(0, 1)
    ax_c.set_ylim(0, 1)
    ax_c.axis("off")
    _rounded_card(ax_c, 0.055, 0.735, 0.89, 0.18, "Two independent cohorts", "GSE80178 and GSE134431\nDFU-versus-DFS", COLORS["blue_light"], COLORS["blue"])
    _rounded_card(ax_c, 0.055, 0.455, 0.89, 0.20, "Unchanged gene rule", "Primary BH-FDR significance in both\n+ same direction + overlap-31 stability", COLORS["gray_light"], COLORS["line"])
    _rounded_card(ax_c, 0.055, 0.245, 0.89, 0.13, "Robust genes: 0", "Valid null robustness result", COLORS["orange_light"], COLORS["orange"])
    _rounded_card(ax_c, 0.055, 0.025, 0.89, 0.14, "Pathway boundary", "Not estimated; no post-hoc enrichment", COLORS["boundary_light"], COLORS["boundary"], dashed=True)
    _arrow(ax_c, (0.50, 0.735), (0.50, 0.655))
    _arrow(ax_c, (0.50, 0.455), (0.50, 0.375))
    ax_c.plot([0.50, 0.50], [0.245, 0.165], color=COLORS["boundary"], lw=0.55, ls=(0, (3, 3)), transform=ax_c.transAxes)

    _panel_header(ax_a, "A", "BH-FDR genes", 0.0)
    _panel_header(ax_b, "B", "Cross-study effect concordance", 0.0)
    # The rounded-box pad extends the visible frame 0.012 axes units leftward.
    _panel_header(ax_c, "C", "Rule outcome and boundary", 0.043)
    return fig


def render_figure4(summary: dict, table: pd.DataFrame, output_dir: Path) -> list[Path]:
    png_path = output_dir / "Figure_4_Cross_Study_Robustness_v2.0_600dpi.png"
    pdf_path = output_dir / "Figure_4_Cross_Study_Robustness_v2.0.pdf"
    for path in (png_path, pdf_path):
        if path.exists():
            raise FileExistsError(f"Output already exists: {path}")

    fig = build_figure4(summary, table)
    expected_pixels = (
        round(WIDTH_MM / 25.4 * FINAL_DPI),
        round(HEIGHT_MM / 25.4 * FINAL_DPI),
    )
    fig.set_size_inches(expected_pixels[0] / FINAL_DPI, expected_pixels[1] / FINAL_DPI, forward=True)
    temporary_png = output_dir / f".{png_path.stem}.{uuid.uuid4().hex}.png"
    try:
        fig.savefig(temporary_png, format="png", dpi=FINAL_DPI, bbox_inches=None, pad_inches=0, facecolor="white", transparent=False)
        with Image.open(temporary_png) as source:
            if source.size != expected_pixels:
                raise RuntimeError(f"Unexpected Figure 4 pixel dimensions: {source.size}")
            source.convert("RGB").save(png_path, format="PNG", dpi=(FINAL_DPI, FINAL_DPI), optimize=True)
    finally:
        if temporary_png.exists():
            temporary_png.unlink()

    fig.set_size_inches(WIDTH_MM / 25.4, HEIGHT_MM / 25.4, forward=True)
    fig.savefig(pdf_path, format="pdf", bbox_inches=None, pad_inches=0, facecolor="white", transparent=False)
    plt.close(fig)
    return [png_path, pdf_path]
