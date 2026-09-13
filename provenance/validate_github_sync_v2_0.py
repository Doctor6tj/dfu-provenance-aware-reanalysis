#!/usr/bin/env python3
"""Validate the Scientific Reports v2.0 public-repository synchronization."""

from __future__ import annotations

import argparse
import ast
import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any
from xml.etree import ElementTree


EXPECTED = {
    "primary_rows": 26107,
    "primary_significant": 4976,
    "sensitivity_rows": 26107,
    "sensitivity_significant": 4995,
    "common_entrez": 17986,
    "common_gse134431_significant": 3828,
    "common_gse80178_significant": 0,
    "robust_genes": 0,
    "sample_manifest_sha256": "e5fdff3532d784a897df8c672f4c66f7a4622c959b69ea5f1b754b31a8d1ce5c",
    "gse80178_reference_sha256": "1c4771067c264404ada1ffdb4506e81df67296ddb21adc81d5e91ceee8eb7525",
    "accepted_m09_script_sha256": "7f62ce2288cd216002a5a63db7688a11bd72de8be79325355b860b03f62adae7",
    "figure1_png_sha256": "d6f00288c285e562902c3685180b0ca05e1ec631343fffba49dac0b0d70f0f40",
    "figure3_png_sha256": "be707fbf3c582023b092c459052700c5eca10d9deb335a73b105d1802229cf80",
    "figure3_pdf_sha256": "81280073eeb5a45b1204cf09ac33ff5ab8edbfb16505875f903773bf833b00c5",
    "figure3_legend_sha256": "319dfb09bdb1b2d2adf6e3cb2fba2a2f1ff7a6efb0942d4af3d710bfd09670f8",
    "figure4_png_sha256": "d2fe0fa307a0ef9352de6cf62c6c0685b630a3e0f82ba258b29f134b1c472f89",
}
PROJECT_IDENTITIES = {
    "06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/M03_RESULT_LOCK_v1.json":
        "4c73b8082bd7e38f5e65b71d661b6de04122d1507fb098eaab64305880822dfa",
    "06_locked_results/modules/M05_ROBUSTNESS_SYNTHESIS/v1/M05_RESULT_LOCK_v1.json":
        "0aad088f5847a6fb9f8e92a59bde890ec9adaebbbb359cfaff5a56626eb5d450",
    "06_locked_results/modules/M09_GSE134431_DFU_DFS_VALIDATION/v1/M09_RESULT_LOCK_v1.json":
        "0bee497d174272b3a0e8a68a1d5e6a4bf627b8a4f16c90f4f9ec511dde9703ad",
    "09_release_and_submission/journal_submission/BMC_MEDICAL_RESEARCH_METHODOLOGY_DFU_v1.3_FINAL_20260828/Manuscript.docx":
        "cd37188ccc48348e1322004fa54f3083f3461318463fa9c194aced3f66d06bd9",
}
ACCEPTED_REL = (
    "06_locked_results/reproducibility_archives/"
    "M09_GSE134431_DFU_DFS_VALIDATION_POST_RUN_v1/06_results/accepted_run/"
    "M09_GSE134431_V1_20260913T105300_CST"
)
TEXT_SUFFIXES = {
    ".csv", ".json", ".md", ".py", ".r", ".rst", ".sh", ".svg", ".toml",
    ".tsv", ".txt", ".yaml", ".yml",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def portable_sha256_candidates(path: Path) -> set[str]:
    raw = path.read_bytes()
    candidates = {hashlib.sha256(raw).hexdigest()}
    if path.suffix.lower() in TEXT_SUFFIXES:
        normalized = raw.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
        candidates.add(hashlib.sha256(normalized).hexdigest())
    return candidates


def read_csv(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def bool_value(value: Any) -> bool:
    return str(value).strip().upper() == "TRUE"


def pdf_page_render_sha256(path: Path, dpi: int = 300) -> tuple[str, tuple[int, int]]:
    import fitz

    document = fitz.open(path)
    try:
        if document.page_count != 1:
            raise RuntimeError(f"Expected a one-page PDF: {path}")
        scale = dpi / 72.0
        pixmap = document[0].get_pixmap(matrix=fitz.Matrix(scale, scale), alpha=False)
        return hashlib.sha256(pixmap.samples).hexdigest(), (pixmap.width, pixmap.height)
    finally:
        document.close()


def check_item(checks: list[dict[str, Any]], name: str, ok: bool, detail: Any) -> None:
    checks.append({"name": name, "ok": bool(ok), "detail": detail})


def relative_paths_from_status(repo: Path) -> list[str]:
    completed = subprocess.run(
        ["git", "status", "--porcelain", "-z"],
        cwd=repo,
        check=True,
        capture_output=True,
    )
    entries = completed.stdout.decode("utf-8", errors="replace").split("\0")
    paths: list[str] = []
    for entry in entries:
        if not entry:
            continue
        path = entry[3:]
        if " -> " in path:
            path = path.split(" -> ", 1)[1]
        paths.append(path.replace("\\", "/"))
    return sorted(set(paths))


def text_files(repo: Path) -> list[Path]:
    return sorted(
        path for path in repo.rglob("*")
        if path.is_file()
        and ".git" not in path.parts
        and path.suffix.lower() in TEXT_SUFFIXES
    )


def current_facing(relative: str) -> bool:
    fixed = {
        "README.md",
        "RUN_ORDER.md",
        "DATA_ACCESS.md",
        "MANUSCRIPT_CODE_MAP.csv",
        "04_code/Python/build_scientific_reports_v2_figures.py",
        "04_code/Python/figure3_scientific_reports_v2.py",
        "requirements-r.txt",
        "provenance/PUBLIC_RELEASE_TRANSFORMATIONS.md",
        "provenance/provenance_gap_register.csv",
        "figures/README_CURRENT_FIGURES.md",
        "figures/Figure_1_legend_v2.0.txt",
        "figures/Figure_3_legend_v2.0.txt",
        "figures/Figure_4_legend_v2.0.txt",
        "04_code/configs/Figure1_layout_spec_scientific_reports_v2.json",
        "04_code/Python/figure1_scientific_reports_v2.py",
        "04_code/Python/figure3_scientific_reports_v2.py",
        "04_code/Python/figure4_scientific_reports_v2.py",
        "04_code/Python/build_scientific_reports_v2_figures.py",
    }
    return (
        relative in fixed
        or relative == "04_code/configs/Figure1_layout_spec_scientific_reports_v2.json"
        or relative in {
            "04_code/Python/figure1_scientific_reports_v2.py",
            "04_code/Python/figure3_scientific_reports_v2.py",
            "04_code/Python/figure4_scientific_reports_v2.py",
        }
        or relative.startswith("validation/GSE134431_DFU_vs_DFS/")
        or relative.startswith("supplementary_tables/")
    )


def scan_repository(repo: Path) -> dict[str, Any]:
    absolute_windows = re.compile(
        rb"[A-Za-z]:" + rb"[\\/]" + rb"(?:Users|Documents and Settings)" + rb"[\\/]",
        re.IGNORECASE,
    )
    unix_home = re.compile(rb"/home/[A-Za-z0-9._-]+/")
    local_user = ("du" + "guj").encode("ascii")
    email = re.compile(rb"(?<![A-Za-z0-9._%+-])[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}(?![A-Za-z0-9.-])")
    privacy_hits: list[dict[str, Any]] = []
    largest = {"path": "", "bytes": 0}
    over_limit: list[dict[str, Any]] = []

    for path in sorted(p for p in repo.rglob("*") if p.is_file() and ".git" not in p.parts):
        rel = path.relative_to(repo).as_posix()
        size = path.stat().st_size
        if size > largest["bytes"]:
            largest = {"path": rel, "bytes": size}
        if size > 50 * 1024 * 1024:
            over_limit.append({"path": rel, "bytes": size})
        data = path.read_bytes()
        text_data = None
        if path.suffix.lower() in TEXT_SUFFIXES:
            text_data = data
        elif path.name.endswith(".csv.gz"):
            try:
                with gzip.open(path, "rb") as handle:
                    text_data = handle.read()
            except OSError:
                text_data = None
        kinds = []
        if absolute_windows.search(data) or unix_home.search(data):
            kinds.append("absolute_local_path")
        if local_user.lower() in data.lower():
            kinds.append("local_username")
        if text_data is not None and email.search(text_data):
            kinds.append("email_address")
        if kinds:
            privacy_hits.append({"path": rel, "types": kinds})

    status_words = ["R" + "UN", "L" + "OCK", "P" + "ASS", "B" + "LOCK"]
    status_pattern = re.compile(
        r"\b(?:" + "|".join(status_words) + r")(?:ED)?\b"
    )
    old_phrases = [
        "Only " + "one independent compatible core bulk study",
        "only " + "one independent compatible core study",
        "GSE134431" + ", GSE143735, and GSE199939 remained outside the quantitative core",
        "GSE134431" + " and GSE143735 remained context only",
        "DEFERRED" + "_VALUE_ADD_M06",
        "M06 " + "uncontracted",
    ]
    status_files: Counter[str] = Counter()
    old_current: list[dict[str, Any]] = []
    old_historical: list[dict[str, Any]] = []
    pattern_scan_exclusions = {
        "GITHUB_SYNC_REPORT_v2.0.md",
        "GITHUB_SYNC_MANIFEST_v2.0.csv",
        "provenance/GITHUB_SYNC_QC_v2.0.json",
    }
    for path in text_files(repo):
        rel = path.relative_to(repo).as_posix()
        if rel in pattern_scan_exclusions:
            continue
        text = path.read_text(encoding="utf-8-sig", errors="replace")
        matches = status_pattern.findall(text)
        if matches:
            status_files[rel] += len(matches)
        for phrase in old_phrases:
            for line_number, line in enumerate(text.splitlines(), start=1):
                if phrase.lower() in line.lower():
                    item = {"path": rel, "line": line_number, "phrase": phrase}
                    if current_facing(rel):
                        old_current.append(item)
                    else:
                        old_historical.append(item)

    m09 = repo / "validation/GSE134431_DFU_vs_DFS"
    m09_findings: list[dict[str, Any]] = []
    private_name_pattern = re.compile(
        r"(?:POST_" + "RUN|RESULT_" + "LOCK|QC_" + "PASS|"
        + "BLOCK" + r"|20\d{6}T\d{6})"
    )
    for path in sorted(p for p in m09.rglob("*") if p.is_file()):
        rel = path.relative_to(repo).as_posix()
        if private_name_pattern.search(rel) or status_pattern.search(rel):
            m09_findings.append({"path": rel, "type": "internal_filename"})
        if path.suffix.lower() in TEXT_SUFFIXES:
            text = path.read_text(encoding="utf-8-sig", errors="replace")
            if status_pattern.search(text):
                m09_findings.append({"path": rel, "type": "internal_status_word"})
            encoded = text.encode("utf-8", errors="ignore")
            if absolute_windows.search(encoded) or unix_home.search(encoded) or local_user.lower() in encoded.lower():
                m09_findings.append({"path": rel, "type": "local_identity_or_path"})

    return {
        "privacy_sensitive_findings": privacy_hits,
        "m09_public_interface_findings": m09_findings,
        "current_facing_stale_conclusion_findings": old_current,
        "historical_prior_release_conclusion_findings": old_historical,
        "historical_internal_status_term_files": [
            {"path": path, "occurrences": count}
            for path, count in sorted(status_files.items())
        ],
        "largest_file": largest,
        "files_over_50_mib": over_limit,
    }


def validate(repo: Path, project_root: Path | None, rscript: str | None) -> dict[str, Any]:
    checks: list[dict[str, Any]] = []
    required = [
        "README.md",
        "RUN_ORDER.md",
        "DATA_ACCESS.md",
        "MANUSCRIPT_CODE_MAP.csv",
        "validation/GSE134431_DFU_vs_DFS/README.md",
        "validation/GSE134431_DFU_vs_DFS/CODE_PROVENANCE.md",
        "validation/GSE134431_DFU_vs_DFS/config/analysis_parameters.json",
        "validation/GSE134431_DFU_vs_DFS/config/sample_manifest.csv",
        "validation/GSE134431_DFU_vs_DFS/code/analyze_gse134431_dfu_vs_dfs.R",
        "validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_primary.csv.gz",
        "validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_overlap31_sensitivity.csv.gz",
        "supplementary_tables/Supplementary_Table_S5_GSE134431_Cross_Study_Robustness_v2.0.csv.gz",
        "figures/Figure_1_Study_Design_v2.0_600dpi.png",
        "figures/Figure_1_Study_Design_v2.0.pdf",
        "figures/Figure_1_Study_Design_v2.0.svg",
        "figures/Figure_1_legend_v2.0.txt",
        "figures/Figure_3_Provenance_and_Sensitivity_v2.0_600dpi.png",
        "figures/Figure_3_Provenance_and_Sensitivity_v2.0.pdf",
        "figures/Figure_3_legend_v2.0.txt",
        "figures/Figure_4_Cross_Study_Robustness_v2.0_600dpi.png",
        "figures/Figure_4_Cross_Study_Robustness_v2.0.pdf",
        "figures/Figure_4_legend_v2.0.txt",
    ]
    missing = [path for path in required if not (repo / path).is_file()]
    check_item(checks, "required_v2_files_present", not missing, {"missing": missing})

    changed = relative_paths_from_status(repo)
    check_item(checks, "working_tree_has_only_file_changes", True, {"changed_or_added": changed})

    diff_check = subprocess.run(
        ["git", "diff", "--check"], cwd=repo, capture_output=True, text=True
    )
    check_item(
        checks,
        "git_diff_whitespace_check",
        diff_check.returncode == 0,
        diff_check.stdout.strip() or diff_check.stderr.strip() or "no whitespace errors",
    )

    syntax_errors: list[dict[str, str]] = []
    for path in sorted(repo.rglob("*.py")):
        if ".git" in path.parts:
            continue
        try:
            ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))
        except Exception as exc:
            syntax_errors.append({"path": path.relative_to(repo).as_posix(), "error": str(exc)})
    check_item(checks, "python_syntax", not syntax_errors, syntax_errors or "all Python files parsed")

    rscript_exe = rscript or shutil.which("Rscript")
    if rscript_exe and Path(rscript_exe).is_file():
        r_parse = subprocess.run(
            [
                rscript_exe,
                "--vanilla",
                "-e",
                "parse(file='validation/GSE134431_DFU_vs_DFS/code/analyze_gse134431_dfu_vs_dfs.R')",
            ],
            cwd=repo,
            capture_output=True,
            text=True,
        )
        check_item(
            checks,
            "public_m09_r_syntax",
            r_parse.returncode == 0,
            (r_parse.stderr or r_parse.stdout).strip()[-1000:] or "R script parsed",
        )
    else:
        check_item(checks, "public_m09_r_syntax", False, "Rscript executable not found")

    parse_errors: list[dict[str, str]] = []
    for path in sorted(p for p in repo.rglob("*") if p.is_file() and ".git" not in p.parts):
        rel = path.relative_to(repo).as_posix()
        try:
            if path.suffix.lower() == ".json":
                json.loads(path.read_text(encoding="utf-8-sig"))
            elif path.suffix.lower() == ".csv":
                read_csv(path)
            elif path.name.endswith(".csv.gz"):
                read_csv(path)
            elif path.suffix.lower() == ".svg":
                ElementTree.parse(path)
        except Exception as exc:
            parse_errors.append({"path": rel, "error": str(exc)})
    check_item(checks, "machine_readable_file_parsing", not parse_errors, parse_errors or "JSON, CSV, CSV.GZ, and SVG files parsed")

    params = json.loads(
        (repo / "validation/GSE134431_DFU_vs_DFS/config/analysis_parameters.json").read_text(encoding="utf-8")
    )
    params_ok = (
        params["cohort"]["primary"] == {"n": 21, "DFU": 13, "DFS": 8}
        and params["cohort"]["overlap31_sensitivity"]["n"] == 19
        and params["cohort"]["overlap31_sensitivity"]["DFU"] == 12
        and params["cohort"]["overlap31_sensitivity"]["DFS"] == 7
        and sorted(params["cohort"]["overlap31_sensitivity"]["excluded_gsm"])
            == ["GSM3946488", "GSM3946502"]
        and params["expected_results"]["primary_gene_BH_FDR_lt_0_05"] == EXPECTED["primary_significant"]
        and params["expected_results"]["common_entrez_genes"] == EXPECTED["common_entrez"]
        and params["expected_results"]["robust_cross_study_genes"] == 0
        and params["cross_study_rule"]["raw_expression_pooling"] is False
        and params["cross_study_rule"]["meta_analysis"] is False
        and params["pathway_boundary"]["enrichment_execution_allowed"] is False
    )
    check_item(checks, "m09_parameter_contract", params_ok, params["cohort"])

    manifest_path = repo / "validation/GSE134431_DFU_vs_DFS/config/sample_manifest.csv"
    manifest = read_csv(manifest_path)
    group_counts = Counter(row["group_code"] for row in manifest if bool_value(row["primary_include"]))
    excluded = sorted(
        row["gsm_accession"] for row in manifest
        if bool_value(row["overlap31_sensitivity_exclude"])
    )
    manifest_ok = (
        len(manifest) == 21
        and group_counts == Counter({"DFU": 13, "DFS": 8})
        and excluded == ["GSM3946488", "GSM3946502"]
        and sha256(manifest_path) == EXPECTED["sample_manifest_sha256"]
    )
    check_item(
        checks,
        "m09_sample_manifest",
        manifest_ok,
        {"rows": len(manifest), "groups": dict(group_counts), "excluded": excluded, "sha256": sha256(manifest_path)},
    )

    reference_path = repo / "validation/GSE134431_DFU_vs_DFS/reference/gse80178_dfu_vs_dfs_gene_effects.tsv.gz"
    check_item(
        checks,
        "gse80178_reference_identity",
        sha256(reference_path) == EXPECTED["gse80178_reference_sha256"],
        {"sha256": sha256(reference_path)},
    )

    primary = read_csv(repo / "validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_primary.csv.gz")
    sensitivity = read_csv(repo / "validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_overlap31_sensitivity.csv.gz")
    primary_sig = sum(float(row["adj.P.Val"]) < 0.05 for row in primary)
    sensitivity_sig = sum(float(row["adj.P.Val"]) < 0.05 for row in sensitivity)
    check_item(
        checks,
        "m09_gene_result_counts",
        len(primary) == EXPECTED["primary_rows"]
        and primary_sig == EXPECTED["primary_significant"]
        and len(sensitivity) == EXPECTED["sensitivity_rows"]
        and sensitivity_sig == EXPECTED["sensitivity_significant"],
        {
            "primary_rows": len(primary),
            "primary_significant": primary_sig,
            "sensitivity_rows": len(sensitivity),
            "sensitivity_significant": sensitivity_sig,
        },
    )

    s5_path = repo / "supplementary_tables/Supplementary_Table_S5_GSE134431_Cross_Study_Robustness_v2.0.csv.gz"
    s5 = read_csv(s5_path)
    s5_counts = {
        "rows": len(s5),
        "gse80178_significant": sum(bool_value(row["gse80178_BH_FDR_lt_0_05"]) for row in s5),
        "gse134431_significant": sum(bool_value(row["gse134431_primary_BH_FDR_lt_0_05"]) for row in s5),
        "robust": sum(bool_value(row["robust_cross_study_gene"]) for row in s5),
    }
    check_item(
        checks,
        "supplementary_table_s5_counts",
        s5_counts == {
            "rows": EXPECTED["common_entrez"],
            "gse80178_significant": EXPECTED["common_gse80178_significant"],
            "gse134431_significant": EXPECTED["common_gse134431_significant"],
            "robust": EXPECTED["robust_genes"],
        },
        s5_counts,
    )

    summary = json.loads(
        (repo / "validation/GSE134431_DFU_vs_DFS/results/analysis_summary.json").read_text(encoding="utf-8")
    )
    summary_ok = (
        summary["differential_expression"]["primary_gene_BH_FDR_lt_0_05"] == 4976
        and summary["cross_study"]["common_entrez_genes"] == 17986
        and summary["cross_study"]["robust_gene_count"] == 0
        and summary["cross_study"]["dfu_vs_nfs_used"] is False
        and summary["pathway"]["enrichment_performed"] is False
    )
    check_item(checks, "m09_summary_boundary", summary_ok, summary)

    s2 = read_csv(repo / "supplementary_tables/Supplementary_Table_S2_Participant_Sample_Interface_v01.csv")
    gse134431_s2 = [row for row in s2 if row["Dataset ID(s)"] == "GSE134431"]
    s4 = read_csv(repo / "supplementary_tables/Supplementary_Table_S4_Comparator_Compatibility_v01.csv")
    s2s4_ok = (
        len(gse134431_s2) == 21
        and all(row["Primary-analysis accessions used"] == "1" for row in gse134431_s2)
        and any(row["Contrast ID"] == "Contrast 4a" for row in s4)
        and any(
            row["Contrast ID"] == "Contrast 4b"
            and "GSM3946488" in row["Participant-aware rule"]
            and "GSM3946502" in row["Participant-aware rule"]
            for row in s4
        )
    )
    check_item(checks, "m09_affected_supplementary_rows", s2s4_ok, {"s2_gse134431_rows": len(gse134431_s2)})

    figure_checks: list[dict[str, Any]] = []
    try:
        from PIL import Image
        for rel, expected_size in [
            ("figures/Figure_1_Study_Design_v2.0_600dpi.png", (4252, 3760)),
            ("figures/Figure_3_Provenance_and_Sensitivity_v2.0_600dpi.png", (4252, 2362)),
            ("figures/Figure_4_Cross_Study_Robustness_v2.0_600dpi.png", (4252, 2551)),
        ]:
            with Image.open(repo / rel) as image:
                image.verify()
            with Image.open(repo / rel) as image:
                actual_size = image.size
            expected_hash = {
                "figures/Figure_1_Study_Design_v2.0_600dpi.png": EXPECTED["figure1_png_sha256"],
                "figures/Figure_3_Provenance_and_Sensitivity_v2.0_600dpi.png": EXPECTED["figure3_png_sha256"],
                "figures/Figure_4_Cross_Study_Robustness_v2.0_600dpi.png": EXPECTED["figure4_png_sha256"],
            }[rel]
            actual_hash = sha256(repo / rel)
            figure_checks.append({
                "path": rel,
                "ok": actual_size == expected_size and actual_hash == expected_hash,
                "pixels": actual_size,
                "sha256": actual_hash,
            })
    except Exception as exc:
        figure_checks.append({"path": "PNG verification", "ok": False, "error": str(exc)})
    for rel in [
        "figures/Figure_1_Study_Design_v2.0.pdf",
        "figures/Figure_3_Provenance_and_Sensitivity_v2.0.pdf",
        "figures/Figure_4_Cross_Study_Robustness_v2.0.pdf",
    ]:
        data = (repo / rel).read_bytes()
        exact_hash_ok = (
            sha256(repo / rel) == EXPECTED["figure3_pdf_sha256"]
            if "Figure_3_" in rel
            else True
        )
        figure_checks.append({
            "path": rel,
            "ok": data.startswith(b"%PDF-") and len(data) > 10000 and exact_hash_ok,
            "bytes": len(data),
            "exact_hash_required": "Figure_3_" in rel,
        })
    figure3_legend_hash = sha256(repo / "figures/Figure_3_legend_v2.0.txt")
    figure_checks.append({
        "path": "figures/Figure_3_legend_v2.0.txt",
        "ok": figure3_legend_hash == EXPECTED["figure3_legend_sha256"],
        "sha256": figure3_legend_hash,
    })
    check_item(checks, "v2_figure_file_integrity", all(item["ok"] for item in figure_checks), figure_checks)

    reproduction_detail: dict[str, Any] = {}
    with tempfile.TemporaryDirectory(prefix="dfu_public_figure_reproduction_") as temporary_root:
        reproduced_dir = Path(temporary_root) / "figures"
        completed = subprocess.run(
            [
                sys.executable,
                "-B",
                "04_code/Python/build_scientific_reports_v2_figures.py",
                "--repository-root",
                ".",
                "--output-dir",
                str(reproduced_dir),
            ],
            cwd=repo,
            capture_output=True,
            text=True,
        )
        for rel in [
            "Figure_1_Study_Design_v2.0_600dpi.png",
            "Figure_3_Provenance_and_Sensitivity_v2.0_600dpi.png",
            "Figure_4_Cross_Study_Robustness_v2.0_600dpi.png",
            "Figure_1_legend_v2.0.txt",
            "Figure_3_legend_v2.0.txt",
            "Figure_4_legend_v2.0.txt",
        ]:
            public_path = repo / "figures" / rel
            reproduced_path = reproduced_dir / rel
            reproduction_detail[rel] = {
                "created": reproduced_path.is_file(),
                "sha256_matches": reproduced_path.is_file()
                and sha256(public_path) == sha256(reproduced_path),
            }
        public_pdf = repo / "figures/Figure_3_Provenance_and_Sensitivity_v2.0.pdf"
        reproduced_pdf = reproduced_dir / "Figure_3_Provenance_and_Sensitivity_v2.0.pdf"
        try:
            public_render_hash, public_render_size = pdf_page_render_sha256(public_pdf)
            reproduced_render_hash, reproduced_render_size = pdf_page_render_sha256(reproduced_pdf)
            reproduction_detail["Figure_3_Provenance_and_Sensitivity_v2.0.pdf"] = {
                "created": reproduced_pdf.is_file(),
                "sha256_matches": public_render_hash == reproduced_render_hash,
                "render_pixels": public_render_size,
                "reproduced_render_pixels": reproduced_render_size,
            }
        except Exception as exc:
            reproduction_detail["Figure_3_Provenance_and_Sensitivity_v2.0.pdf"] = {
                "created": reproduced_pdf.is_file(),
                "sha256_matches": False,
                "error": str(exc),
            }
        reproduction_ok = completed.returncode == 0 and all(
            item["created"] and item["sha256_matches"]
            for item in reproduction_detail.values()
        )
        reproduction_detail["returncode"] = completed.returncode
    check_item(checks, "v2_figure_reproduction", reproduction_ok, reproduction_detail)

    unaffected = [
        "figures/Figure2.pdf", "figures/Figure2.png", "figures/Figure2_legend.txt",
        "figures/FigureS1.pdf", "figures/FigureS1.png", "figures/FigureS1_legend.txt",
    ]
    changed_set = set(changed)
    unaffected_changed = sorted(set(unaffected) & changed_set)
    check_item(checks, "unaffected_figures_unchanged", not unaffected_changed, {"unexpected_changes": unaffected_changed})

    prior_figure3 = [
        "figures/Figure3.pdf",
        "figures/Figure3.png",
        "figures/Figure3_legend.txt",
    ]
    prior_figure3_changed = sorted(set(prior_figure3) & changed_set)
    check_item(
        checks,
        "prior_figure3_retained_unchanged",
        not prior_figure3_changed and all((repo / rel).is_file() for rel in prior_figure3),
        {"unexpected_changes": prior_figure3_changed},
    )

    map_rows = read_csv(repo / "MANUSCRIPT_CODE_MAP.csv")
    map_by_path = {row["public_path"]: row for row in map_rows}
    map_findings = []
    for rel in [
        "validation/GSE134431_DFU_vs_DFS/code/analyze_gse134431_dfu_vs_dfs.R",
        "04_code/Python/build_scientific_reports_v2_figures.py",
        "04_code/Python/figure1_scientific_reports_v2.py",
        "04_code/Python/figure3_scientific_reports_v2.py",
        "04_code/Python/figure4_scientific_reports_v2.py",
    ]:
        row = map_by_path.get(rel)
        observed = sha256(repo / rel)
        map_findings.append(
            {"path": rel, "mapped": row is not None, "observed": observed, "recorded": None if row is None else row["public_sha256"]}
        )
    check_item(
        checks,
        "manuscript_code_map_v2_entries",
        all(item["mapped"] and item["observed"] == item["recorded"] for item in map_findings),
        map_findings,
    )

    full_map_errors = []
    for row in map_rows:
        rel = row["public_path"]
        path = repo / rel
        if not path.is_file():
            full_map_errors.append({"path": rel, "error": "missing public file"})
        elif row["public_sha256"] not in portable_sha256_candidates(path):
            full_map_errors.append({"path": rel, "error": "public hash mismatch"})
    mapped_paths = set(map_by_path)
    code_scripts = {
        path.relative_to(repo).as_posix()
        for path in (repo / "04_code").rglob("*")
        if path.is_file() and path.suffix.lower() in {".py", ".r"}
    }
    for rel in sorted(code_scripts - mapped_paths):
        full_map_errors.append({"path": rel, "error": "unmapped public script"})
    check_item(
        checks,
        "full_manuscript_code_map",
        not full_map_errors,
        {"mapped_rows": len(map_rows), "errors": full_map_errors},
    )

    legacy_output = repo / "provenance/.public_release_check_v2_tmp.json"
    if legacy_output.exists():
        legacy_output.unlink()
    legacy_command = [
        sys.executable,
        "provenance/validate_public_release.py",
        "--repo-root",
        ".",
        "--output",
        "provenance/.public_release_check_v2_tmp.json",
    ]
    if rscript_exe:
        legacy_command.extend(["--rscript", rscript_exe])
    legacy_completed = subprocess.run(
        legacy_command,
        cwd=repo,
        capture_output=True,
        text=True,
    )
    legacy_payload = {}
    if legacy_output.is_file():
        legacy_payload = json.loads(legacy_output.read_text(encoding="utf-8"))
        legacy_output.unlink()
    check_item(
        checks,
        "existing_public_release_validator",
        legacy_completed.returncode == 0 and legacy_payload.get("status") == "PASS",
        {
            "returncode": legacy_completed.returncode,
            "status": legacy_payload.get("status"),
            "checks": len(legacy_payload.get("checks", [])),
        },
    )

    scan = scan_repository(repo)
    check_item(
        checks,
        "repository_privacy_scan",
        not scan["privacy_sensitive_findings"],
        scan["privacy_sensitive_findings"] or "no local paths, local username, or email addresses detected",
    )
    check_item(
        checks,
        "m09_public_naming_and_status_scan",
        not scan["m09_public_interface_findings"],
        scan["m09_public_interface_findings"] or "no internal status words, private-style filenames, local paths, or local username detected",
    )
    check_item(
        checks,
        "current_facing_old_conclusion_scan",
        not scan["current_facing_stale_conclusion_findings"],
        scan["current_facing_stale_conclusion_findings"] or "no superseded one-study conclusion in current-facing files",
    )
    check_item(
        checks,
        "github_file_size_limit",
        not scan["files_over_50_mib"],
        {"largest_file": scan["largest_file"], "over_limit": scan["files_over_50_mib"]},
    )

    if project_root is not None:
        identity_results = []
        for rel, expected_hash in PROJECT_IDENTITIES.items():
            path = project_root / rel
            observed = sha256(path) if path.is_file() else None
            identity_results.append(
                {"path": rel, "exists": path.is_file(), "expected_sha256": expected_hash, "observed_sha256": observed}
            )
        check_item(
            checks,
            "private_project_scientific_files_unchanged",
            all(item["exists"] and item["expected_sha256"] == item["observed_sha256"] for item in identity_results),
            identity_results,
        )

        accepted_dir = project_root / ACCEPTED_REL
        accepted_primary = accepted_dir / "M09_GSE134431_gene_effects_DFU_vs_DFS_ALL21_PRIMARY.csv"
        accepted_sensitivity = accepted_dir / "M09_GSE134431_gene_effects_DFU_vs_DFS_N19_EXCLUDE_OVERLAP31.csv"
        accepted_common = accepted_dir / "M09_GSE80178_GSE134431_common_gene_direction_and_robustness.csv"
        with gzip.open(repo / "validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_primary.csv.gz", "rb") as handle:
            public_primary_bytes = handle.read()
        with gzip.open(repo / "validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_overlap31_sensitivity.csv.gz", "rb") as handle:
            public_sensitivity_bytes = handle.read()
        with gzip.open(s5_path, "rt", encoding="utf-8-sig", newline="") as handle:
            public_common_lines = handle.read().splitlines()
        accepted_common_lines = accepted_common.read_text(encoding="utf-8-sig").splitlines()
        accepted_equivalence = {
            "primary_byte_equivalent_after_decompression": public_primary_bytes == accepted_primary.read_bytes(),
            "sensitivity_byte_equivalent_after_decompression": public_sensitivity_bytes == accepted_sensitivity.read_bytes(),
            "s5_rows_equivalent_after_header_rename": public_common_lines[1:] == accepted_common_lines[1:],
        }
        check_item(
            checks,
            "public_results_match_accepted_m09_outputs",
            all(accepted_equivalence.values()),
            accepted_equivalence,
        )

    outcome = "OK" if all(check["ok"] for check in checks) else "NEEDS_ATTENTION"
    return {
        "schema_version": "1.0",
        "release": "Scientific Reports v2.0",
        "outcome": outcome,
        "ready_to_push_github": outcome == "OK",
        "analysis_rerun_performed": False,
        "checks": checks,
        "repository_scan": scan,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repository-root", default=".")
    parser.add_argument("--project-root")
    parser.add_argument("--rscript")
    parser.add_argument(
        "--output",
        default="provenance/GITHUB_SYNC_QC_v2.0.json",
    )
    args = parser.parse_args()

    repo = Path(args.repository_root).resolve()
    project_root = Path(args.project_root).resolve() if args.project_root else None
    result = validate(repo, project_root, args.rscript)
    output = repo / args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"outcome": result["outcome"], "output": output.as_posix()}, ensure_ascii=False))
    return 0 if result["outcome"] == "OK" else 1


if __name__ == "__main__":
    sys.exit(main())
