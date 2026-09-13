#!/usr/bin/env python3
"""Rebuild the current Scientific Reports v2.0 figures.

The script reads accepted public result objects and performs figure rendering
only. It does not fit models, adjust P values, calculate correlations, or
perform pathway enrichment.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil

import numpy as np
import pandas as pd

from figure1_scientific_reports_v2 import render_figure1
from figure3_scientific_reports_v2 import render_figure3
from figure4_scientific_reports_v2 import render_figure4


def assert_accepted_sources(summary: dict, table: pd.DataFrame) -> None:
    primary = summary["cohort"]["primary"]
    sensitivity = summary["cohort"]["overlap31_sensitivity"]
    observed = {
        "primary": [primary["n"], primary["DFU"], primary["DFS"]],
        "sensitivity": [sensitivity["n"], sensitivity["DFU"], sensitivity["DFS"]],
        "excluded": sensitivity["excluded_gsm"],
        "full_hits": summary["differential_expression"]["primary_gene_BH_FDR_lt_0_05"],
        "common": summary["cross_study"]["common_entrez_genes"],
        "common_80178_hits": summary["cross_study"]["gse80178_primary_BH_FDR_lt_0_05_in_common_space"],
        "common_134431_hits": summary["cross_study"]["gse134431_primary_BH_FDR_lt_0_05_in_common_space"],
        "robust": summary["cross_study"]["robust_gene_count"],
        "dfu_nfs_used": summary["cross_study"]["dfu_vs_nfs_used"],
        "enrichment": summary["pathway"]["enrichment_performed"],
    }
    expected = {
        "primary": [21, 13, 8],
        "sensitivity": [19, 12, 7],
        "excluded": ["GSM3946488", "GSM3946502"],
        "full_hits": 4976,
        "common": 17986,
        "common_80178_hits": 0,
        "common_134431_hits": 3828,
        "robust": 0,
        "dfu_nfs_used": False,
        "enrichment": False,
    }
    if observed != expected:
        raise RuntimeError(f"Accepted summary differs from the documented release: {observed}")

    required_columns = {
        "gse80178_logFC",
        "gse134431_primary_logFC",
        "same_nonzero_primary_direction",
        "robust_cross_study_gene",
    }
    if not required_columns.issubset(table.columns):
        raise RuntimeError(f"Missing columns: {sorted(required_columns - set(table.columns))}")
    if len(table) != 17986:
        raise RuntimeError(f"Expected 17,986 comparable genes; observed {len(table)}")
    if not np.isfinite(table["gse80178_logFC"]).all():
        raise RuntimeError("GSE80178 accepted effects contain non-finite values")
    if not np.isfinite(table["gse134431_primary_logFC"]).all():
        raise RuntimeError("GSE134431 accepted effects contain non-finite values")
    robust = table["robust_cross_study_gene"].astype(str).str.upper().eq("TRUE")
    if int(robust.sum()) != 0:
        raise RuntimeError("The accepted robust-gene count is not zero")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository-root", type=Path, default=Path("."))
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    root = args.repository_root.resolve()
    output_dir = args.output_dir
    if not output_dir.is_absolute():
        output_dir = root / output_dir
    if output_dir.exists():
        raise FileExistsError(f"Output directory already exists: {output_dir}")
    output_dir.mkdir(parents=True)

    summary = json.loads(
        (root / "validation/GSE134431_DFU_vs_DFS/results/analysis_summary.json").read_text(
            encoding="utf-8"
        )
    )
    table = pd.read_csv(
        root
        / "supplementary_tables/Supplementary_Table_S5_GSE134431_Cross_Study_Robustness_v2.0.csv.gz",
        low_memory=False,
    )
    assert_accepted_sources(summary, table)

    render_figure1(root, output_dir)
    render_figure4(summary, table, output_dir)
    render_figure3(root, output_dir)

    shutil.copyfile(
        root / "figures/Figure_1_legend_v2.0.txt",
        output_dir / "Figure_1_legend_v2.0.txt",
    )
    shutil.copyfile(
        root / "figures/Figure_3_legend_v2.0.txt",
        output_dir / "Figure_3_legend_v2.0.txt",
    )
    shutil.copyfile(
        root / "figures/Figure_4_legend_v2.0.txt",
        output_dir / "Figure_4_legend_v2.0.txt",
    )
    print(f"Created Scientific Reports v2.0 Figures 1, 3, and 4 in {output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
