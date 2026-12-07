#!/usr/bin/env python3
"""Build a Figure 1 candidate from the prior layout and corrected source summary."""

import argparse
import importlib.util
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import cairosvg
import pandas as pd


def load_renderer(path):
    spec = importlib.util.spec_from_file_location("figure1_layout_renderer", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repository-root", type=Path, required=True)
    parser.add_argument("--cross-summary", type=Path, required=True)
    parser.add_argument("--gse134431-summary", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--final", action="store_true", help="Create a PDF and render at 600 dpi")
    args = parser.parse_args()
    repository = args.repository_root.resolve()
    layout_path = repository / "04_code/configs/Figure1_layout_spec_scientific_reports_v2.json"
    renderer_path = repository / "04_code/vendor/figure_skills/sq5_v4.3/tools/render_layout_spec.py"
    layout = json.loads(layout_path.read_text(encoding="utf-8"))
    summary = dict(pd.read_csv(args.cross_summary).values.tolist())
    bulk = json.loads(args.gse134431_summary.read_text(encoding="utf-8"))
    full_hits = bulk["differential_expression"]["primary_gene_BH_FDR_lt_0_05"]
    nodes = {node["id"]: node for node in layout["nodes"]}
    synthesis = nodes["N_SYNTHESIS"]["text_blocks"][1]
    synthesis["lines"] = [
        f"Common Entrez space: {int(summary['common_entrez_genes']):,} genes | rule met: {int(summary['robust_cross_study_genes']):,}",
        f"GSE134431 full-universe BH-FDR genes: {full_hits:,}",
        "Single-cell analysis provided supporting healing context",
    ]
    boundary = nodes["N_BOUNDARY"]["text_blocks"][1]
    boundary["lines"] = [
        "Two-cohort rule requires significance and direction stability",
        "Pathway robustness was not estimated; no post-hoc enrichment",
        "Associations require independent prospective validation",
    ]
    layout["figure_id"] = "Figure1_platform2_correction_candidate_v1"
    layout["candidate_version"] = "platform2_correction_candidate_v1"
    args.output_dir.mkdir(parents=True, exist_ok=False)
    (args.output_dir / "Figure1_layout_spec.json").write_text(
        json.dumps(layout, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    renderer = load_renderer(renderer_path)
    svg = renderer.make_svg(layout)
    root = ET.fromstring(svg)
    width_mm = float(layout["publication"]["target_width_mm"])
    height_mm = width_mm * layout["canvas"]["height_px"] / layout["canvas"]["width_px"]
    root.set("width", f"{width_mm:.6f}mm")
    root.set("height", f"{height_mm:.6f}mm")
    svg_text = ET.tostring(root, encoding="unicode")
    svg_path = args.output_dir / "Figure1_candidate.svg"
    svg_path.write_text(svg_text, encoding="utf-8")
    dpi = 600 if args.final else 300
    cairosvg.svg2png(
        bytestring=svg_text.encode("utf-8"),
        write_to=str(args.output_dir / "Figure1_candidate.png"),
        output_width=round(width_mm / 25.4 * dpi),
        output_height=round(height_mm / 25.4 * dpi),
    )
    if args.final:
        cairosvg.svg2pdf(
            bytestring=svg_text.encode("utf-8"),
            write_to=str(args.output_dir / "Figure1.pdf"),
        )


if __name__ == "__main__":
    main()
