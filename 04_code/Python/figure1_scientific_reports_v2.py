#!/usr/bin/env python3
"""Render Scientific Reports v2.0 Figure 1 from its public layout specification."""

from __future__ import annotations

import importlib.util
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import cairosvg
from PIL import Image


FIGURE_STEM = "Figure_1_Study_Design_v2.0"
FINAL_DPI = 600


def _load_renderer(path: Path):
    module_spec = importlib.util.spec_from_file_location("figure1_public_renderer", path)
    if module_spec is None or module_spec.loader is None:
        raise RuntimeError(f"Unable to load Figure 1 renderer: {path}")
    module = importlib.util.module_from_spec(module_spec)
    sys.modules[module_spec.name] = module
    module_spec.loader.exec_module(module)
    return module


def _physical_svg(svg_text: str, width_mm: float, height_mm: float) -> str:
    root = ET.fromstring(svg_text)
    root.set("width", f"{width_mm:.6f}mm")
    root.set("height", f"{height_mm:.6f}mm")
    return ET.tostring(root, encoding="unicode")


def render_figure1(repository_root: Path, output_dir: Path) -> list[Path]:
    layout_path = repository_root / "04_code/configs/Figure1_layout_spec_scientific_reports_v2.json"
    renderer_path = repository_root / "04_code/vendor/figure_skills/sq5_v4.3/tools/render_layout_spec.py"
    layout = __import__("json").loads(layout_path.read_text(encoding="utf-8"))
    if layout.get("status") != "Scientific Reports v2.0 public layout":
        raise RuntimeError("Unexpected Figure 1 layout specification")

    canvas_w = int(layout["canvas"]["width_px"])
    canvas_h = int(layout["canvas"]["height_px"])
    width_mm = float(layout["publication"]["target_width_mm"])
    height_mm = width_mm * canvas_h / canvas_w
    final_w = round(width_mm / 25.4 * FINAL_DPI)
    final_h = round(final_w * canvas_h / canvas_w)

    renderer = _load_renderer(renderer_path)
    svg_text = _physical_svg(renderer.make_svg(layout), width_mm, height_mm)
    svg_path = output_dir / f"{FIGURE_STEM}.svg"
    pdf_path = output_dir / f"{FIGURE_STEM}.pdf"
    png_path = output_dir / f"{FIGURE_STEM}_600dpi.png"
    for path in (svg_path, pdf_path, png_path):
        if path.exists():
            raise FileExistsError(f"Output already exists: {path}")

    svg_path.write_text(svg_text, encoding="utf-8")
    cairosvg.svg2pdf(bytestring=svg_text.encode("utf-8"), write_to=str(pdf_path))
    cairosvg.svg2png(
        bytestring=svg_text.encode("utf-8"),
        write_to=str(png_path),
        output_width=final_w,
        output_height=final_h,
    )
    with Image.open(png_path) as source:
        if source.size != (final_w, final_h):
            raise RuntimeError(f"Unexpected Figure 1 pixel dimensions: {source.size}")
        source.convert("RGB").save(
            png_path, format="PNG", dpi=(FINAL_DPI, FINAL_DPI), optimize=True
        )
    return [svg_path, pdf_path, png_path]
