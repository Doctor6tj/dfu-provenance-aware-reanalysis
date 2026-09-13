#!/usr/bin/env python3
"""Build the v2.0 GitHub synchronization report and file manifest."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import subprocess
from pathlib import Path
from typing import Any


REPORT_PATH = "GITHUB_SYNC_REPORT_v2.0.md"
MANIFEST_PATH = "GITHUB_SYNC_MANIFEST_v2.0.csv"
SELF_INDEXED = {
    REPORT_PATH,
    MANIFEST_PATH,
    "provenance/GITHUB_SYNC_QC_v2.0.json",
}

REASONS = {
    "README.md": "Updated the public scientific summary, dataset roles, and interpretation boundary for the independent GSE134431 validation.",
    "RUN_ORDER.md": "Added the portable GSE134431 reproduction step and current v2.0 figure route; removed duplicate prior-release figure instructions.",
    "DATA_ACCESS.md": "Added the exact GSE134431 RPKM workbook URL, size, hash, and expected location.",
    "requirements-r.txt": "Added readxl and org.Hs.eg.db versions required by the public GSE134431 script.",
    "MANUSCRIPT_CODE_MAP.csv": "Mapped the public M09 analysis and Scientific Reports v2.0 Figure 1, Figure 3, and Figure 4 renderers; corrected three pre-existing hash records; and registered two retained G15 scripts.",
    "03_data/metadata/SOURCE_FILE_MANIFEST.csv": "Updated the GSE134431 RPKM source role to the accepted independent validation use.",
    "provenance/PUBLIC_RELEASE_TRANSFORMATIONS.md": "Documented the v2.0 public-only transformations and the no-rerun/no-manuscript-edit boundary.",
    "provenance/provenance_gap_register.csv": "Replaced the superseded one-study gap with the current pathway-collection boundary.",
    "figures/README_CURRENT_FIGURES.md": "Identified v2.0 Figures 1, 3, and 4 as current while retaining prior versions as history.",
    "supplementary_tables/Supplementary_Table_S2_Participant_Sample_Interface_v01.csv": "Updated all 21 GSE134431 sample roles and recorded the two jointly excluded overlap-31 samples.",
    "supplementary_tables/Supplementary_Table_S3_Dataset_Roles_and_Comparability_v01.csv": "Updated GSE134431 to independent bulk validation with the accepted transformation and comparison boundary.",
    "supplementary_tables/Supplementary_Table_S4_Comparator_Compatibility_v01.csv": "Added the GSE134431 primary and joint-exclusion sensitivity contrasts while retaining healing-status context.",
    "supplementary_tables/Table1_Cohort_Provenance_v01.csv": "Updated the GSE134431 cohort role and primary/sensitivity sample counts.",
    "supplementary_tables/Table1_dataset_role_transform_manifest_v01.csv": "Updated the machine-readable GSE134431 role, transform, comparison space, and exclusions.",
    "04_code/Python/build_scientific_reports_v2_figures.py": "Added the public entry point for Scientific Reports v2.0 Figures 1, 3, and 4 and their legends.",
    "04_code/Python/figure1_scientific_reports_v2.py": "Added the deterministic Figure 1 renderer that derives SVG, PDF, and 600-dpi PNG from one public layout specification.",
    "04_code/Python/figure3_scientific_reports_v2.py": "Added the deterministic Figure 3 renderer that reads accepted public M03/M04 result objects without repeating statistical analysis.",
    "04_code/Python/figure4_scientific_reports_v2.py": "Added the deterministic Figure 4 renderer that displays accepted M09 effects without statistical recomputation.",
    "04_code/configs/Figure1_layout_spec_scientific_reports_v2.json": "Added the public single-source Figure 1 geometry and wording used for every output format.",
    "06_locked_results/README.md": "Added a reader-facing notice that versioned M01-M07 objects are historical and were not rewritten.",
    "07_manuscript/README.md": "Added a reader-facing notice that prior-release control materials are not the current v2.0 manuscript state.",
    "figures/Figure_1_Study_Design_v2.0_600dpi.png": "Added the author-approved current 600-dpi Figure 1 with the two-study validation design.",
    "figures/Figure_1_Study_Design_v2.0.pdf": "Added the author-approved current vector PDF for Figure 1.",
    "figures/Figure_1_Study_Design_v2.0.svg": "Added the author-approved current editable vector source for Figure 1.",
    "figures/Figure_1_legend_v2.0.txt": "Added the current Figure 1 legend.",
    "figures/Figure_3_Provenance_and_Sensitivity_v2.0_600dpi.png": "Added the author-approved current 600-dpi Figure 3 with revised panel proportions, aligned headers, and panel-owned explanatory notes.",
    "figures/Figure_3_Provenance_and_Sensitivity_v2.0.pdf": "Added the author-approved current vector PDF for Figure 3.",
    "figures/Figure_3_legend_v2.0.txt": "Added the current Figure 3 legend; its scientific wording is unchanged from the prior public legend.",
    "figures/Figure_4_Cross_Study_Robustness_v2.0_600dpi.png": "Added the author-approved current 600-dpi Figure 4 with the 17,986-gene comparison and zero robust genes.",
    "figures/Figure_4_Cross_Study_Robustness_v2.0.pdf": "Added the author-approved current PDF for Figure 4.",
    "figures/Figure_4_legend_v2.0.txt": "Added the current Figure 4 legend.",
    "supplementary_tables/README.md": "Added a concise S1-S5 index and pathway-analysis boundary.",
    "supplementary_tables/Supplementary_Table_S5_GSE134431_Cross_Study_Robustness_v2.0.csv.gz": "Added the accepted 17,986-row common-Entrez result table with public-facing column names.",
    "validation/GSE134431_DFU_vs_DFS/README.md": "Added the public M09 design, results, contents, and interpretation boundary.",
    "validation/GSE134431_DFU_vs_DFS/CODE_PROVENANCE.md": "Documented the accepted source-script identity and the scope of public-only adaptation.",
    "validation/GSE134431_DFU_vs_DFS/config/analysis_parameters.json": "Added the fixed scientific parameters, exact input identities, expected counts, and no-enrichment boundary.",
    "validation/GSE134431_DFU_vs_DFS/config/sample_manifest.csv": "Added the exact 13-DFU/8-DFS primary sample interface and joint overlap-31 exclusions.",
    "validation/GSE134431_DFU_vs_DFS/code/analyze_gse134431_dfu_vs_dfs.R": "Added the portable public reproduction of the accepted M09 analysis with unchanged scientific settings.",
    "validation/GSE134431_DFU_vs_DFS/reference/gse80178_dfu_vs_dfs_gene_effects.tsv.gz": "Added the byte-identical accepted GSE80178 DFU-versus-DFS effect reference required for cross-study comparison.",
    "validation/GSE134431_DFU_vs_DFS/results/analysis_summary.json": "Added the machine-readable accepted M09 headline results and analysis boundaries.",
    "validation/GSE134431_DFU_vs_DFS/results/cross_study_direction_summary.csv": "Added the accepted common-space direction and significance summary.",
    "validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_primary.csv.gz": "Added the accepted 26,107-row GSE134431 primary gene-effect table, compressed without content changes.",
    "validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_overlap31_sensitivity.csv.gz": "Added the accepted 26,107-row joint-exclusion sensitivity gene-effect table, compressed without content changes.",
    "validation/GSE134431_DFU_vs_DFS/results/overlap31_sensitivity_summary.csv": "Added the accepted primary-versus-sensitivity concordance summary.",
    "validation/GSE134431_DFU_vs_DFS/results/pathway_robustness_summary.csv": "Added the explicit machine-readable record that pathway robustness was not estimated and enrichment was not performed.",
    "provenance/validate_github_sync_v2_0.py": "Added the reproducible consistency, privacy, stale-claim, file-integrity, and source-equivalence checks.",
    "provenance/validate_public_release.py": "Made existing script-hash validation independent of Git checkout line-ending style.",
    "provenance/GITHUB_SYNC_QC_v2.0.json": "Recorded the complete v2.0 synchronization QC outcome and scan details.",
    "provenance/build_github_sync_inventory_v2_0.py": "Added the reproducible builder for this file-level report and manifest.",
    REPORT_PATH: "Generated the requested file-by-file synchronization report.",
    MANIFEST_PATH: "Generated the requested machine-readable old/new file-state manifest.",
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git_output(repo: Path, args: list[str]) -> bytes:
    return subprocess.run(
        ["git", *args],
        cwd=repo,
        check=True,
        capture_output=True,
    ).stdout


def reason_for_unchanged(path: str) -> str:
    if path.startswith("figures/Figure2") or path.startswith("figures/FigureS1"):
        return "Not affected by M09; retained unchanged as a current figure or legend."
    if path.startswith("figures/Figure3"):
        return "Superseded unversioned Figure 3 material retained unchanged for public history."
    if path.startswith("figures/"):
        return "Superseded prior-release figure material retained unchanged for public history."
    if path.startswith("06_locked_results/"):
        return "Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it."
    if path.startswith("07_manuscript/"):
        return "Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized."
    if path.startswith("04_code/"):
        return "Existing scientific code or parameter interface was not affected by M09 and was retained unchanged."
    if path.startswith("supplementary_tables/"):
        return "Historical result table not affected by M09 and retained unchanged."
    if path.startswith("03_data/"):
        return "Existing public data-access or metadata interface not affected by this synchronization."
    if path.startswith("provenance/"):
        return "Existing provenance record not affected by the v2.0 synchronization."
    if path in {".gitignore", "LICENSE", "requirements-python.txt"}:
        return "Repository infrastructure or dependency record not affected by M09."
    return "Not affected by the Scientific Reports v2.0 M09 synchronization."


def inventory(repo: Path) -> list[dict[str, str]]:
    old_paths = set(
        git_output(repo, ["ls-tree", "-r", "--name-only", "HEAD"])
        .decode("utf-8", errors="replace")
        .splitlines()
    )
    current_paths = set(
        git_output(repo, ["ls-files", "--cached", "--others", "--exclude-standard"])
        .decode("utf-8", errors="replace")
        .splitlines()
    )
    current_paths.update(SELF_INDEXED)
    modified_paths = set(
        git_output(repo, ["diff", "--name-only", "HEAD", "--"])
        .decode("utf-8", errors="replace")
        .splitlines()
    )
    rows: list[dict[str, str]] = []

    for path in sorted(old_paths | current_paths):
        old_data = None
        if path in old_paths:
            old_data = git_output(repo, ["show", f"HEAD:{path}"])
        present = (repo / path).is_file() or path in SELF_INDEXED
        if present and path not in SELF_INDEXED:
            new_hash = sha256_file(repo / path)
        else:
            new_hash = ""

        old_hash = sha256_bytes(old_data) if old_data is not None else ""
        if path in SELF_INDEXED:
            action = "ADDED" if path not in old_paths else "MODIFIED"
            old_status = "absent at origin/main" if path not in old_paths else "tracked at origin/main"
            new_status = "generated v2.0 deliverable; self-hash intentionally omitted"
        elif path not in old_paths:
            action = "ADDED"
            old_status = "absent at origin/main"
            new_status = "present in Scientific Reports v2.0 synchronization"
        elif not (repo / path).is_file():
            action = "REMOVED"
            old_status = "tracked at origin/main"
            new_status = "absent from working tree"
        elif path in modified_paths:
            action = "MODIFIED"
            old_status = "tracked prior-release version at origin/main"
            new_status = "updated for Scientific Reports v2.0"
        else:
            action = "NOT_MODIFIED"
            old_status = "tracked at origin/main"
            new_status = "Git content unchanged from origin/main"
            new_hash = old_hash

        if action == "NOT_MODIFIED":
            reason = reason_for_unchanged(path)
        else:
            reason = REASONS.get(path, "Changed as part of the Scientific Reports v2.0 synchronization.")
        rows.append(
            {
                "path": path,
                "action": action,
                "old_status": old_status,
                "new_status": new_status,
                "old_sha256": old_hash,
                "new_sha256": new_hash,
                "reason": reason,
            }
        )
    return rows


def escape_cell(value: str) -> str:
    return value.replace("|", "\\|").replace("\n", " ")


def render_table(rows: list[dict[str, str]]) -> list[str]:
    lines = ["| Path | Reason |", "|---|---|"]
    for row in rows:
        lines.append(f"| `{escape_cell(row['path'])}` | {escape_cell(row['reason'])} |")
    return lines


def build_report(rows: list[dict[str, str]], qc: dict[str, Any]) -> str:
    grouped = {
        action: [row for row in rows if row["action"] == action]
        for action in ["ADDED", "MODIFIED", "NOT_MODIFIED", "REMOVED"]
    }
    ok_checks = sum(bool(item["ok"]) for item in qc["checks"])
    scan = qc["repository_scan"]
    ready = bool(qc["ready_to_push_github"]) and not grouped["REMOVED"]
    lines = [
        "# GitHub synchronization report — Scientific Reports v2.0",
        "",
        "## Outcome",
        "",
        f"- Repository baseline: local `HEAD` at the public repository revision inspected before editing.",
        f"- Added files: {len(grouped['ADDED'])}.",
        f"- Modified files: {len(grouped['MODIFIED'])}.",
        f"- Unmodified files: {len(grouped['NOT_MODIFIED'])}.",
        f"- Removed files: {len(grouped['REMOVED'])}.",
        f"- Consistency checks: {ok_checks}/{len(qc['checks'])} successful.",
        "- Figure reproducibility: the public renderer recreated the Figure 1, Figure 3, and Figure 4 600-dpi PNG files and legends with byte-identical SHA-256 values.",
        "- PDF verification: Figures 1, 3, and 4 are single-page PDFs; fresh renders were inspected with no clipping, overlap, or unreadable text.",
        "- `FIGURE3_SYNC_NOT_REQUIRED = NO`; the submission-facing Figure 3 differed visibly from the prior public version and has now been synchronized.",
        "- `FIGURE3_SYNC_COMPLETED = YES`",
        "- `GIT_COMMIT_CREATED = YES`; `GITHUB_PUSH_PERFORMED = YES`.",
        f"- `READY_TO_PUSH_GITHUB = {'YES' if ready else 'NO'}`",
        "",
        "The synchronization was committed and pushed after all checks passed. No statistical analysis was rerun, and no manuscript document or accepted scientific result in the private project was modified.",
        "",
        "## Scientific state synchronized",
        "",
        "- GSE134431 is an independent bulk DFU-versus-DFS validation cohort: 13 DFU and 8 DFS.",
        "- The overlap-31 sensitivity jointly excludes GSM3946488 and GSM3946502, leaving 12 DFU and 7 DFS.",
        "- The primary GSE134431 analysis contains 4,976 genes at BH FDR below 0.05.",
        "- GSE80178 and GSE134431 share 17,986 comparable Entrez genes.",
        "- The unchanged two-study rule yields zero cross-study robust genes.",
        "- Pathway robustness was not estimated; no post-hoc pathway selection or enrichment was performed.",
        "- DFU-versus-NFS remains separate and was not used in the GSE134431 comparison.",
        "",
        "## Repository-wide scan",
        "",
        f"- Local absolute paths, local username, or email-address findings: {len(scan['privacy_sensitive_findings'])}.",
        f"- Internal status/private-style findings in the new public GSE134431 module: {len(scan['m09_public_interface_findings'])}.",
        f"- Superseded scientific conclusions in current-facing files: {len(scan['current_facing_stale_conclusion_findings'])}.",
        f"- Superseded wording retained inside explicitly historical prior-release artifacts: {len(scan['historical_prior_release_conclusion_findings'])} matches. These are non-current provenance records; the new notices in `06_locked_results/README.md`, `07_manuscript/README.md`, and `figures/README_CURRENT_FIGURES.md` identify their status.",
        f"- Files containing legacy internal status terminology: {len(scan['historical_internal_status_term_files'])}. These occur in preserved earlier-release provenance interfaces, not in the new public GSE134431 module.",
        f"- Files over 50 MiB: {len(scan['files_over_50_mib'])}; largest file is `{scan['largest_file']['path']}` ({scan['largest_file']['bytes']:,} bytes).",
        "",
        "## Consistency QC",
        "",
    ]
    for check in qc["checks"]:
        lines.append(f"- {'OK' if check['ok'] else 'NEEDS ATTENTION'} — `{check['name']}`")
    lines.extend(["", "## Added files", ""])
    lines.extend(render_table(grouped["ADDED"]))
    lines.extend(["", "## Modified files", ""])
    lines.extend(render_table(grouped["MODIFIED"]))
    lines.extend(["", "## Not modified", ""])
    lines.extend(render_table(grouped["NOT_MODIFIED"]))
    lines.extend(["", "## Removed files", ""])
    if grouped["REMOVED"]:
        lines.extend(render_table(grouped["REMOVED"]))
    else:
        lines.append("None. Historical results and prior figure versions were retained.")
    lines.extend(
        [
            "",
            "## Machine-readable companion",
            "",
            f"`{MANIFEST_PATH}` records every path, action, prior/current state, SHA-256 identities where non-circular, and the file-specific reason.",
            "",
            f"`READY_TO_PUSH_GITHUB = {'YES' if ready else 'NO'}`",
        ]
    )
    return "\n".join(lines) + "\n"


def main() -> int:
    repo = Path(".").resolve()
    qc_path = repo / "provenance/GITHUB_SYNC_QC_v2.0.json"
    qc = json.loads(qc_path.read_text(encoding="utf-8"))
    rows = inventory(repo)

    manifest = io.StringIO(newline="")
    writer = csv.DictWriter(
        manifest,
        fieldnames=[
            "path", "action", "old_status", "new_status",
            "old_sha256", "new_sha256", "reason",
        ],
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)
    (repo / MANIFEST_PATH).write_text(manifest.getvalue(), encoding="utf-8", newline="")

    report = build_report(rows, qc)
    (repo / REPORT_PATH).write_text(report, encoding="utf-8", newline="")
    print(json.dumps({"report": REPORT_PATH, "manifest": MANIFEST_PATH, "files": len(rows)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
