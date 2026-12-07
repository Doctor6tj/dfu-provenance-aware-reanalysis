> Historical v2.0 synchronization report. Its GSE80178 platform-dependent results are superseded by the 2.0 ST correction; see `PLATFORM2_CORRECTION_REPORT.md` and `README.md`.

# GitHub synchronization report — Scientific Reports v2.0

## Outcome

- Repository baseline: local `HEAD` at the public repository revision inspected before editing.
- Added files: 36.
- Modified files: 15.
- Unmodified files: 165.
- Removed files: 0.
- Consistency checks: 26/26 successful.
- Figure reproducibility: the public renderer recreated the Figure 1, Figure 3, and Figure 4 600-dpi PNG files and legends with byte-identical SHA-256 values.
- PDF verification: Figures 1, 3, and 4 are single-page PDFs; fresh renders were inspected with no clipping, overlap, or unreadable text.
- `FIGURE3_SYNC_NOT_REQUIRED = NO`; the submission-facing Figure 3 differed visibly from the prior public version and has now been synchronized.
- `FIGURE3_SYNC_COMPLETED = YES`
- `GIT_COMMIT_CREATED = YES`; `GITHUB_PUSH_PERFORMED = YES`.
- `READY_TO_PUSH_GITHUB = YES`

The synchronization was committed and pushed after all checks passed. No statistical analysis was rerun, and no manuscript document or accepted scientific result in the private project was modified.

## Scientific state synchronized

- GSE134431 is an independent bulk DFU-versus-DFS validation cohort: 13 DFU and 8 DFS.
- The overlap-31 sensitivity jointly excludes GSM3946488 and GSM3946502, leaving 12 DFU and 7 DFS.
- The primary GSE134431 analysis contains 4,976 genes at BH FDR below 0.05.
- GSE80178 and GSE134431 share 17,986 comparable Entrez genes.
- The unchanged two-study rule yields zero cross-study robust genes.
- Pathway robustness was not estimated; no post-hoc pathway selection or enrichment was performed.
- DFU-versus-NFS remains separate and was not used in the GSE134431 comparison.

## Repository-wide scan

- Local absolute paths, local username, or email-address findings: 0.
- Internal status/private-style findings in the new public GSE134431 module: 0.
- Superseded scientific conclusions in current-facing files: 0.
- Superseded wording retained inside explicitly historical prior-release artifacts: 17 matches. These are non-current provenance records; the new notices in `06_locked_results/README.md`, `07_manuscript/README.md`, and `figures/README_CURRENT_FIGURES.md` identify their status.
- Files containing legacy internal status terminology: 32. These occur in preserved earlier-release provenance interfaces, not in the new public GSE134431 module.
- Files over 50 MiB: 0; largest file is `06_locked_results/modules/M05_ROBUSTNESS_SYNTHESIS/v1/accepted_candidate/M05_gene_robustness_adjudication.tsv.gz` (2,455,942 bytes).

## Consistency QC

- OK — `required_v2_files_present`
- OK — `working_tree_has_only_file_changes`
- OK — `git_diff_whitespace_check`
- OK — `python_syntax`
- OK — `public_m09_r_syntax`
- OK — `machine_readable_file_parsing`
- OK — `m09_parameter_contract`
- OK — `m09_sample_manifest`
- OK — `gse80178_reference_identity`
- OK — `m09_gene_result_counts`
- OK — `supplementary_table_s5_counts`
- OK — `m09_summary_boundary`
- OK — `m09_affected_supplementary_rows`
- OK — `v2_figure_file_integrity`
- OK — `v2_figure_reproduction`
- OK — `unaffected_figures_unchanged`
- OK — `prior_figure3_retained_unchanged`
- OK — `manuscript_code_map_v2_entries`
- OK — `full_manuscript_code_map`
- OK — `existing_public_release_validator`
- OK — `repository_privacy_scan`
- OK — `m09_public_naming_and_status_scan`
- OK — `current_facing_old_conclusion_scan`
- OK — `github_file_size_limit`
- OK — `private_project_scientific_files_unchanged`
- OK — `public_results_match_accepted_m09_outputs`

## Added files

| Path | Reason |
|---|---|
| `04_code/Python/build_scientific_reports_v2_figures.py` | Added the public entry point for Scientific Reports v2.0 Figures 1, 3, and 4 and their legends. |
| `04_code/Python/figure1_scientific_reports_v2.py` | Added the deterministic Figure 1 renderer that derives SVG, PDF, and 600-dpi PNG from one public layout specification. |
| `04_code/Python/figure3_scientific_reports_v2.py` | Added the deterministic Figure 3 renderer that reads accepted public M03/M04 result objects without repeating statistical analysis. |
| `04_code/Python/figure4_scientific_reports_v2.py` | Added the deterministic Figure 4 renderer that displays accepted M09 effects without statistical recomputation. |
| `04_code/configs/Figure1_layout_spec_scientific_reports_v2.json` | Added the public single-source Figure 1 geometry and wording used for every output format. |
| `06_locked_results/README.md` | Added a reader-facing notice that versioned M01-M07 objects are historical and were not rewritten. |
| `07_manuscript/README.md` | Added a reader-facing notice that prior-release control materials are not the current v2.0 manuscript state. |
| `GITHUB_SYNC_MANIFEST_v2.0.csv` | Generated the requested machine-readable old/new file-state manifest. |
| `GITHUB_SYNC_REPORT_v2.0.md` | Generated the requested file-by-file synchronization report. |
| `figures/Figure_1_Study_Design_v2.0.pdf` | Added the author-approved current vector PDF for Figure 1. |
| `figures/Figure_1_Study_Design_v2.0.svg` | Added the author-approved current editable vector source for Figure 1. |
| `figures/Figure_1_Study_Design_v2.0_600dpi.png` | Added the author-approved current 600-dpi Figure 1 with the two-study validation design. |
| `figures/Figure_1_legend_v2.0.txt` | Added the current Figure 1 legend. |
| `figures/Figure_3_Provenance_and_Sensitivity_v2.0.pdf` | Added the author-approved current vector PDF for Figure 3. |
| `figures/Figure_3_Provenance_and_Sensitivity_v2.0_600dpi.png` | Added the author-approved current 600-dpi Figure 3 with revised panel proportions, aligned headers, and panel-owned explanatory notes. |
| `figures/Figure_3_legend_v2.0.txt` | Added the current Figure 3 legend; its scientific wording is unchanged from the prior public legend. |
| `figures/Figure_4_Cross_Study_Robustness_v2.0.pdf` | Added the author-approved current PDF for Figure 4. |
| `figures/Figure_4_Cross_Study_Robustness_v2.0_600dpi.png` | Added the author-approved current 600-dpi Figure 4 with the 17,986-gene comparison and zero robust genes. |
| `figures/Figure_4_legend_v2.0.txt` | Added the current Figure 4 legend. |
| `provenance/GITHUB_SYNC_QC_v2.0.json` | Recorded the complete v2.0 synchronization QC outcome and scan details. |
| `provenance/build_github_sync_inventory_v2_0.py` | Added the reproducible builder for this file-level report and manifest. |
| `provenance/validate_github_sync_v2_0.py` | Added the reproducible consistency, privacy, stale-claim, file-integrity, and source-equivalence checks. |
| `supplementary_tables/README.md` | Added a concise S1-S5 index and pathway-analysis boundary. |
| `supplementary_tables/Supplementary_Table_S5_GSE134431_Cross_Study_Robustness_v2.0.csv.gz` | Added the accepted 17,986-row common-Entrez result table with public-facing column names. |
| `validation/GSE134431_DFU_vs_DFS/CODE_PROVENANCE.md` | Documented the accepted source-script identity and the scope of public-only adaptation. |
| `validation/GSE134431_DFU_vs_DFS/README.md` | Added the public M09 design, results, contents, and interpretation boundary. |
| `validation/GSE134431_DFU_vs_DFS/code/analyze_gse134431_dfu_vs_dfs.R` | Added the portable public reproduction of the accepted M09 analysis with unchanged scientific settings. |
| `validation/GSE134431_DFU_vs_DFS/config/analysis_parameters.json` | Added the fixed scientific parameters, exact input identities, expected counts, and no-enrichment boundary. |
| `validation/GSE134431_DFU_vs_DFS/config/sample_manifest.csv` | Added the exact 13-DFU/8-DFS primary sample interface and joint overlap-31 exclusions. |
| `validation/GSE134431_DFU_vs_DFS/reference/gse80178_dfu_vs_dfs_gene_effects.tsv.gz` | Added the byte-identical accepted GSE80178 DFU-versus-DFS effect reference required for cross-study comparison. |
| `validation/GSE134431_DFU_vs_DFS/results/analysis_summary.json` | Added the machine-readable accepted M09 headline results and analysis boundaries. |
| `validation/GSE134431_DFU_vs_DFS/results/cross_study_direction_summary.csv` | Added the accepted common-space direction and significance summary. |
| `validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_overlap31_sensitivity.csv.gz` | Added the accepted 26,107-row joint-exclusion sensitivity gene-effect table, compressed without content changes. |
| `validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_primary.csv.gz` | Added the accepted 26,107-row GSE134431 primary gene-effect table, compressed without content changes. |
| `validation/GSE134431_DFU_vs_DFS/results/overlap31_sensitivity_summary.csv` | Added the accepted primary-versus-sensitivity concordance summary. |
| `validation/GSE134431_DFU_vs_DFS/results/pathway_robustness_summary.csv` | Added the explicit machine-readable record that pathway robustness was not estimated and enrichment was not performed. |

## Modified files

| Path | Reason |
|---|---|
| `03_data/metadata/SOURCE_FILE_MANIFEST.csv` | Updated the GSE134431 RPKM source role to the accepted independent validation use. |
| `DATA_ACCESS.md` | Added the exact GSE134431 RPKM workbook URL, size, hash, and expected location. |
| `MANUSCRIPT_CODE_MAP.csv` | Mapped the public M09 analysis and Scientific Reports v2.0 Figure 1, Figure 3, and Figure 4 renderers; corrected three pre-existing hash records; and registered two retained G15 scripts. |
| `README.md` | Updated the public scientific summary, dataset roles, and interpretation boundary for the independent GSE134431 validation. |
| `RUN_ORDER.md` | Added the portable GSE134431 reproduction step and current v2.0 figure route; removed duplicate prior-release figure instructions. |
| `figures/README_CURRENT_FIGURES.md` | Identified v2.0 Figures 1, 3, and 4 as current while retaining prior versions as history. |
| `provenance/PUBLIC_RELEASE_TRANSFORMATIONS.md` | Documented the v2.0 public-only transformations and the no-rerun/no-manuscript-edit boundary. |
| `provenance/provenance_gap_register.csv` | Replaced the superseded one-study gap with the current pathway-collection boundary. |
| `provenance/validate_public_release.py` | Made existing script-hash validation independent of Git checkout line-ending style. |
| `requirements-r.txt` | Added readxl and org.Hs.eg.db versions required by the public GSE134431 script. |
| `supplementary_tables/Supplementary_Table_S2_Participant_Sample_Interface_v01.csv` | Updated all 21 GSE134431 sample roles and recorded the two jointly excluded overlap-31 samples. |
| `supplementary_tables/Supplementary_Table_S3_Dataset_Roles_and_Comparability_v01.csv` | Updated GSE134431 to independent bulk validation with the accepted transformation and comparison boundary. |
| `supplementary_tables/Supplementary_Table_S4_Comparator_Compatibility_v01.csv` | Added the GSE134431 primary and joint-exclusion sensitivity contrasts while retaining healing-status context. |
| `supplementary_tables/Table1_Cohort_Provenance_v01.csv` | Updated the GSE134431 cohort role and primary/sensitivity sample counts. |
| `supplementary_tables/Table1_dataset_role_transform_manifest_v01.csv` | Updated the machine-readable GSE134431 role, transform, comparison space, and exclusions. |

## Not modified

| Path | Reason |
|---|---|
| `.gitignore` | Repository infrastructure or dependency record not affected by M09. |
| `02_protocol_and_design/MVM_PLAN.json` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `02_protocol_and_design/locks/L3_ANALYSIS_STATISTICAL_PLAN_v1.json` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `02_protocol_and_design/locks/M03_QC_ROUTE_AUTHOR_DECISION_20260825.json` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `03_data/metadata/CANDIDATE_DATASET_REGISTRY.csv` | Existing public data-access or metadata interface not affected by this synchronization. |
| `03_data/metadata/M01_GSE68183_GSE80178_PRIMARY_EVIDENCE_REGISTRY_v1.csv` | Existing public data-access or metadata interface not affected by this synchronization. |
| `03_data/metadata/M01_PRIMARY_EVIDENCE_SOURCE_MANIFEST_v1.csv` | Existing public data-access or metadata interface not affected by this synchronization. |
| `03_data/metadata/M01_REMAINING_PRIMARY_EVIDENCE_SOURCE_MANIFEST_v1.csv` | Existing public data-access or metadata interface not affected by this synchronization. |
| `03_data/metadata/hash_manifests/copied/GSE165816_counts.csv` | Existing public data-access or metadata interface not affected by this synchronization. |
| `04_code/Python/build_figure1.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/export_figure1.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/export_result_figures.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/export_result_figures_base.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/figure23_builders.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/finalize_result_figure_exports.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/g15_revise_figure1_scientific_boundaries_v1.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/g15_revise_figure4_estimability_v1.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/m01_extract_gse165816_participant_map.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/m01_metadata_adjudication.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/m01_provenance_audit.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/m01_remaining_dataset_audit.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/m02_build_cohort_harmonization_interfaces.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/m05_run_robustness_synthesis_v1.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/m07_convert_csv_counts_to_sparse_mtx_v1.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/m07_convert_full_core_to_sparse_mtx_v1.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/panel_header_layout.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/prepare_supplementary_tables.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/result_figure_builders.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/result_figure_layout.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/Python/validate_panel_headers.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/R/build_figureS1.R` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/R/export_figureS1.R` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/R/m03_run_gse80178_core_v3.R` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/R/m04_run_naive_vs_aware_sensitivity_v1.R` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/R/m07_full_analysis_helpers_v1.R` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/R/m07_pilot_helpers_v1.R` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/R/m07_run_full_core_analysis_v1.R` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M02_comparator_compatibility_rules_v1.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M03_GSE80178_sample_manifest_sensitivity_exclude_GSM2114233_v1.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M03_GSE80178_sample_manifest_v1.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M04_GSE68183_control_alias_manifest_v1.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M04_GSE80178_alias_control_manifest_v1.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M04_sensitivity_axes_v1.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M05_evidence_tier_rules_v1.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M05_robustness_adjudication_rules_v1.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/configs/M07_full_core_foot_libraries_v1.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/environments/M03_R_v1/R_version.txt` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/environments/M03_R_v1/critical_packages.csv` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/environments/M03_R_v1/environment_manifest.txt` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/environments/M03_R_v1/method_api_snapshot_v1.txt` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/environments/M03_R_v1/sessionInfo.txt` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/environments/M07_full_core_v1/environment_manifest_v1.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/environments/M07_full_core_v1/package_install_manifest_v1.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/environments/M07_full_core_v1/r_environment_v1.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/parameter_manifests/M02_cohort_harmonization_parameters_v1.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/parameter_manifests/M03_WITHIN_STUDY_EFFECTS_primary_parameters_v2.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/parameter_manifests/M03_WITHIN_STUDY_EFFECTS_sensitivity_exclude_GSM2114233_parameters_v2.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/parameter_manifests/M04_NAIVE_VS_AWARE_SENSITIVITY_parameters_v1.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/parameter_manifests/M05_ROBUSTNESS_SYNTHESIS_parameters_v1.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/parameter_manifests/M07_SINGLE_CELL_CONTEXT_full_core_parameters_v1.json` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/vendor/figure_skills/sq3_v2.3-beta.1/R/layout_contracts_v2_3.R` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/vendor/figure_skills/sq3_v2.3-beta.1/tools/validate_layout_contract.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/vendor/figure_skills/sq5_v4.3/tools/make_hotspot_crops.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/vendor/figure_skills/sq5_v4.3/tools/render_layout_spec.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/vendor/figure_skills/sq5_v4.3/tools/validate_layout_spec.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/vendor/figure_skills/sq5_v4.3/tools/validate_rendered_output.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/vendor/figure_skills/sq5_v4.3/tools/validate_reproducibility_package.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `04_code/vendor/figure_skills/sq5_v4.3/tools/validate_visual_grammar.py` | Existing scientific code or parameter interface was not affected by M09 and was retained unchanged. |
| `05_analysis_steps/M07_SINGLE_CELL_CONTEXT/preflight/M07_SOURCE_LINKED_ANNOTATION_DICTIONARY_v1_20260826/M07_CELL_TYPE_LABEL_CROSSWALK_v1.csv` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `05_analysis_steps/M07_SINGLE_CELL_CONTEXT/preflight/M07_SOURCE_LINKED_ANNOTATION_DICTIONARY_v1_20260826/M07_HE_FIBRO_PRESPECIFIED_SIGNATURE_v1.csv` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `05_analysis_steps/M07_SINGLE_CELL_CONTEXT/preflight/M07_SOURCE_LINKED_ANNOTATION_DICTIONARY_v1_20260826/M07_PRIMARY_FOOT_ANNOTATION_DICTIONARY_v1.csv` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `05_analysis_steps/M07_SINGLE_CELL_CONTEXT/runs/M07_FULL_CORE_V1_20260826T000000Z/02_r_full/M07_FULL_UMAP_COORDINATES_v1.csv.gz` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_closeout/CANDIDATE_DATASET_REGISTRY_after_M01_closeout.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_closeout/M01_CLOSEOUT_RESULT_LOCK_v1.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_closeout/M01_GSE199939_AUTHOR_DECISION_20260825.md` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_metadata_adjudication/M01_METADATA_RESULT_LOCK_v1.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_metadata_adjudication/dataset_relationship_decision.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_metadata_adjudication/gse68183_gse80178_pair_adjudication.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_metadata_adjudication/participant_sample_map_candidate.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_remaining_dataset_audit/gse165816_participant_sample_map.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_remaining_dataset_audit/gse165816_supplement_participant_map.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_remaining_dataset_audit/remaining_dataset_role_decisions.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_remaining_dataset_audit/remaining_dataset_sample_registry.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M02_COHORT_HARMONIZATION/v1/M02_RESULT_LOCK_v1.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M02_COHORT_HARMONIZATION/v1/M02_accession_level_manifest.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M02_COHORT_HARMONIZATION/v1/M02_comparator_compatibility_matrix.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M02_COHORT_HARMONIZATION/v1/M02_participant_level_manifest.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/M03_ACCEPTED_OBJECT_MANIFEST_v1.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/M03_RESULT_LOCK_v1.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/primary_all12/M03_feature_annotation_mapping.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/primary_all12/M03_gene_effects_DFU_vs_DFS.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/primary_all12/M03_gene_effects_DFU_vs_FS_NAIVE.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/primary_all12/M03_gene_effects_DFU_vs_NFS.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/sensitivity_n11_exclude_GSM2114233/M03_feature_annotation_mapping.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/sensitivity_n11_exclude_GSM2114233/M03_gene_effects_DFU_vs_DFS.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/sensitivity_n11_exclude_GSM2114233/M03_gene_effects_DFU_vs_FS_NAIVE.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M03_WITHIN_STUDY_EFFECTS/v1/sensitivity_n11_exclude_GSM2114233/M03_gene_effects_DFU_vs_NFS.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M04_NAIVE_VS_AWARE_SENSITIVITY/v1/M04_ACCEPTED_OBJECT_MANIFEST_v1.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M04_NAIVE_VS_AWARE_SENSITIVITY/v1/M04_RESULT_LOCK_v1.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M04_NAIVE_VS_AWARE_SENSITIVITY/v1/accepted_candidate/M04_axis_interpretation_summary.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M04_NAIVE_VS_AWARE_SENSITIVITY/v1/accepted_candidate/M04_gene_comparator_classification_ALL12_PRIMARY.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M04_NAIVE_VS_AWARE_SENSITIVITY/v1/accepted_candidate/M04_gene_comparator_classification_N11_EXCLUDE_GSM2114233_SENSITIVITY.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M04_NAIVE_VS_AWARE_SENSITIVITY/v1/accepted_candidate/M04_reuse_axis_summary.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M05_ROBUSTNESS_SYNTHESIS/v1/M05_ACCEPTED_OBJECT_MANIFEST_v1.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M05_ROBUSTNESS_SYNTHESIS/v1/M05_RESULT_LOCK_v1.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M05_ROBUSTNESS_SYNTHESIS/v1/accepted_candidate/M05_evidence_tier_summary.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M05_ROBUSTNESS_SYNTHESIS/v1/accepted_candidate/M05_figure4_source.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M05_ROBUSTNESS_SYNTHESIS/v1/accepted_candidate/M05_gene_robustness_adjudication.tsv.gz` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M05_ROBUSTNESS_SYNTHESIS/v1/accepted_candidate/M05_sensitivity_only_gene_table.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M07_SINGLE_CELL_CONTEXT/full_core_v1/M07_FULL_CORE_ACCEPTED_OBJECT_MANIFEST_v1.csv` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `06_locked_results/modules/M07_SINGLE_CELL_CONTEXT/full_core_v1/M07_FULL_CORE_RESULT_LOCK_v1.json` | Historical accepted result or interface retained unchanged; the preservation boundary prohibits rewriting it. |
| `07_manuscript/control_manifests/G7_MANUSCRIPT_CONTROL_v1_20260826/claim_evidence_map.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/control_manifests/G7_MANUSCRIPT_CONTROL_v1_20260826/dataset_role_transform_manifest.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/control_manifests/G7_MANUSCRIPT_CONTROL_v1_20260826/result_fact_ledger.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/Figure1_workflow/deliveries/v02_visual_candidate_20260826_attempt03/Figure1_design_blueprint_v02.md` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/Figure1_workflow/deliveries/v02_visual_candidate_20260826_attempt03/Figure1_environment_v02.json` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/Figure1_workflow/deliveries/v02_visual_candidate_20260826_attempt03/Figure1_layout_spec_v02.json` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/Figure1_workflow/deliveries/v02_visual_candidate_20260826_attempt03/Figure1_legend_v02.md` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/Figure1_workflow/deliveries/v02_visual_candidate_20260826_attempt03/Figure1_source_manifest_v02.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/Figure1_workflow/deliveries/v02_visual_candidate_20260826_attempt03/Figure1_visual_v02.png` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/Figure1_workflow/deliveries/v02_visual_candidate_20260826_attempt03/qc/Figure1_candidate_build_QC_v02.json` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/Figure1_workflow/deliveries/v02_visual_candidate_20260826_attempt03/qc/Figure1_manual_visual_QC_v02.json` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/candidates/G8_FIGURE_CANDIDATES_v01_20260826/FigureS1_Single_Cell_v03_layout_repair/source_data/FigureS1_celltype_display_mapping_v03.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/candidates/G8_FIGURE_CANDIDATES_v01_20260826/FigureS1_Single_Cell_v03_layout_repair/source_data/FigureS1_celltype_global_fdr_summary_v03.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/candidates/G8_FIGURE_CANDIDATES_v01_20260826/FigureS1_Single_Cell_v03_layout_repair/source_data/FigureS1_eligible_participant_abundance_v03.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/candidates/G8_FIGURE_CANDIDATES_v01_20260826/FigureS1_Single_Cell_v03_layout_repair/source_data/FigureS1_umap_cell_counts_v03.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `07_manuscript/figures/candidates/G8_FIGURE_CANDIDATES_v01_20260826/FigureS1_Single_Cell_v03_layout_repair/source_data/FigureS1_umap_label_positions_v03.csv` | Prior-release manuscript-control artifact retained unchanged; no manuscript editing was authorized. |
| `08_qc/M03_V3_FINAL_DOD_AND_STATE_QC_20260825.json` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `08_qc/M04_FINAL_DOD_AND_STATE_QC_v2_20260825.json` | Not affected by the Scientific Reports v2.0 M09 synchronization. |
| `LICENSE` | Repository infrastructure or dependency record not affected by M09. |
| `figures/Figure1_Study_Design_G15_v03.pdf` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure1_Study_Design_G15_v03.svg` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure1_Study_Design_G15_v03_600dpi.png` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure1_Study_Design_v02_600dpi.png` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure1_Study_Design_v02_final.pdf` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure1_Study_Design_v02_final.svg` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure1_layout_spec_G15_v03.json` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure1_legend_G15_v03.txt` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure1_legend_v02_final.txt` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure2.pdf` | Not affected by M09; retained unchanged as a current figure or legend. |
| `figures/Figure2.png` | Not affected by M09; retained unchanged as a current figure or legend. |
| `figures/Figure2_legend.txt` | Not affected by M09; retained unchanged as a current figure or legend. |
| `figures/Figure3.pdf` | Superseded unversioned Figure 3 material retained unchanged for public history. |
| `figures/Figure3.png` | Superseded unversioned Figure 3 material retained unchanged for public history. |
| `figures/Figure3_legend.txt` | Superseded unversioned Figure 3 material retained unchanged for public history. |
| `figures/Figure4.pdf` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure4.png` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure4_Robustness_G15_v03.pdf` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure4_Robustness_G15_v03_600dpi.png` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure4_legend.txt` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/Figure4_legend_G15_v03.txt` | Superseded prior-release figure material retained unchanged for public history. |
| `figures/FigureS1.pdf` | Not affected by M09; retained unchanged as a current figure or legend. |
| `figures/FigureS1.png` | Not affected by M09; retained unchanged as a current figure or legend. |
| `figures/FigureS1_legend.txt` | Not affected by M09; retained unchanged as a current figure or legend. |
| `provenance/G15_INTERPRETATION_CORRECTION.md` | Existing provenance record not affected by the v2.0 synchronization. |
| `provenance/M01_PARTICIPANT_MAP_EQUIVALENCE_QC.json` | Existing provenance record not affected by the v2.0 synchronization. |
| `provenance/RELEASE_QC.json` | Existing provenance record not affected by the v2.0 synchronization. |
| `provenance/SUPPLEMENTARY_TABLE_REBUILD_QC.json` | Existing provenance record not affected by the v2.0 synchronization. |
| `provenance/analysis_parameters.json` | Existing provenance record not affected by the v2.0 synchronization. |
| `provenance/environment_manifest.json` | Existing provenance record not affected by the v2.0 synchronization. |
| `provenance/random_seed_manifest.csv` | Existing provenance record not affected by the v2.0 synchronization. |
| `provenance/result_object_manifest.csv` | Existing provenance record not affected by the v2.0 synchronization. |
| `provenance/run_manifest.json` | Existing provenance record not affected by the v2.0 synchronization. |
| `requirements-python.txt` | Repository infrastructure or dependency record not affected by M09. |
| `supplementary_tables/Supplementary_Table_S1_Exact_Sample_Reuse_v01.csv` | Historical result table not affected by M09 and retained unchanged. |

## Removed files

None. Historical results and prior figure versions were retained.

## Machine-readable companion

`GITHUB_SYNC_MANIFEST_v2.0.csv` records every path, action, prior/current state, SHA-256 identities where non-circular, and the file-specific reason.

`READY_TO_PUSH_GITHUB = YES`
