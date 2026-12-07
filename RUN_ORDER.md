# Run order

## Corrected GSE80178 platform and cross-study comparison

The earlier GSE80178 commands further down reproduce the historical 1.0 ST configuration. Use the 2.0 ST correction below for current GSE80178-derived results. Install `pd.hugene.2.0.st` 3.14.1 and `hugene20sttranscriptcluster.db` 8.8.0 alongside the recorded R dependencies. The source arrays and other inputs are listed in `DATA_ACCESS.md`.

```bash
Rscript --vanilla 04_code/R/m03_run_gse80178_platform2_correction_v1.R \
  03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar \
  04_code/configs/M03_GSE80178_sample_manifest_v1.csv \
  04_code/parameter_manifests/M03_PLATFORM2_CORRECTION_primary_v1.json \
  outputs/platform2_primary

Rscript --vanilla 04_code/R/m03_run_gse80178_platform2_correction_v1.R \
  03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar \
  04_code/configs/M03_GSE80178_sample_manifest_sensitivity_exclude_GSM2114233_v1.csv \
  04_code/parameter_manifests/M03_PLATFORM2_CORRECTION_sensitivity_exclude_GSM2114233_v1.json \
  outputs/platform2_sensitivity

Rscript --vanilla 04_code/R/compare_gse80178_platform2_gse134431_v1.R \
  outputs/platform2_primary/M03_gene_effects_DFU_vs_DFS.tsv.gz \
  validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_primary.csv.gz \
  validation/GSE134431_DFU_vs_DFS/results/gse134431_gene_effects_overlap31_sensitivity.csv.gz \
  outputs/platform2_cross_study
```

The corrected reuse analysis below reads the included, checksum-verified corrected GSE80178 effect tables under `05_analysis_steps/M03_PLATFORM2_CORRECTION/runs`. Each retained output manifest lists the complete original run inventory; only the analysis inputs and selected result tables needed for this repository are distributed.

```bash
Rscript --vanilla 04_code/R/m04_run_platform2_correction_v1.R \
  03_data/raw_external_READ_ONLY/GSE68183/GSE68183_RAW.tar \
  03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar \
  04_code/parameter_manifests/M04_PLATFORM2_CORRECTION_v1.json \
  outputs/platform2_reuse
```

Generate Figures 3 and 4 from the included source tables. Add `--final` for 600-dpi PNG and vector PDF output.

```bash
python 04_code/Python/plot_platform2_corrected_figures.py \
  --reuse validation/GSE134431_DFU_vs_DFS/results/platform2_correction/reuse/M04_reuse_axis_summary.csv \
  --primary 05_analysis_steps/M03_PLATFORM2_CORRECTION/runs/primary_v1/M03_result_summary.json \
  --sensitivity 05_analysis_steps/M03_PLATFORM2_CORRECTION/runs/sensitivity_v1/M03_result_summary.json \
  --cross-summary validation/GSE134431_DFU_vs_DFS/results/platform2_correction/cross_study_direction_summary.csv \
  --cross-table validation/GSE134431_DFU_vs_DFS/results/platform2_correction/cross_study_gene_comparison.csv.gz \
  --output-dir outputs/platform2_figures --final
```

Generate the corrected Figure 1 from the versioned layout and summary. CairoSVG requires a working Cairo installation.

```bash
python 04_code/Python/plot_platform2_corrected_figure1.py \
  --repository-root . \
  --cross-summary validation/GSE134431_DFU_vs_DFS/results/platform2_correction/cross_study_direction_summary.csv \
  --gse134431-summary validation/GSE134431_DFU_vs_DFS/results/analysis_summary.json \
  --output-dir outputs/platform2_figure1 --final

Rscript --vanilla 04_code/R/export_figureS1_corrected_categories_v1.R . outputs/categories_figureS1
```

## Historical execution routes

These commands and their pre-correction figure and cross-study products reproduce the prior release and are not current platform-corrected results.

Run commands from the repository root. Use a new output directory for every run; the scientific entry points intentionally refuse overwrite. Raw-data analysis can be skipped when only the accepted manuscript objects need to be rebuilt.

## 1. Provenance audit and metadata adjudication

The promoted provenance entry point implements the exact-object overlap pilot.

```bash
python 04_code/Python/m01_provenance_audit.py \
  --registry 03_data/metadata/CANDIDATE_DATASET_REGISTRY.csv \
  --mode pilot \
  --gse80178-raw-tar 03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar \
  --gse68183-raw-tar 03_data/raw_external_READ_ONLY/GSE68183/GSE68183_RAW.tar \
  --source-manifest 03_data/metadata/SOURCE_FILE_MANIFEST.csv \
  --output-dir outputs/M01_provenance_pilot
```

Extract the GSE165816 participant/sample authority from the public supplementary workbook:

```bash
python 04_code/Python/m01_extract_gse165816_participant_map.py \
  03_data/raw_external_READ_ONLY/primary_evidence/M01_remaining_datasets/PMC8748704_supplementaryFiles/41467_2021_27801_MOESM4_ESM.xlsx \
  outputs/gse165816_supplement_participant_map.csv \
  outputs/gse165816_supplement_participant_map_summary.json
```

The accepted adjudicated interfaces under `06_locked_results/modules/M01_PROVENANCE_AUDIT` are the inputs to M02. The remaining-dataset audit can be reconstructed with `m01_remaining_dataset_audit.py` after obtaining the four GEO family archives listed in `DATA_ACCESS.md`.

## 2. Cohort harmonization

```bash
python 04_code/Python/m02_build_cohort_harmonization_interfaces.py \
  --participant-map 06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_metadata_adjudication/participant_sample_map_candidate.csv \
  --pair-map 06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_metadata_adjudication/gse68183_gse80178_pair_adjudication.csv \
  --remaining-registry 06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_remaining_dataset_audit/remaining_dataset_sample_registry.csv \
  --gse165816-map 06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_remaining_dataset_audit/gse165816_participant_sample_map.csv \
  --candidate-registry 06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_closeout/CANDIDATE_DATASET_REGISTRY_after_M01_closeout.csv \
  --m01-closeout-lock 06_locked_results/modules/M01_PROVENANCE_AUDIT/v1_closeout/M01_CLOSEOUT_RESULT_LOCK_v1.json \
  --parameters 04_code/parameter_manifests/M02_cohort_harmonization_parameters_v1.json \
  --comparator-rules 04_code/configs/M02_comparator_compatibility_rules_v1.json \
  --output-dir outputs/M02_harmonization
```

## 3. GSE80178 bulk within-study analysis

Primary all-12 profile:

```bash
Rscript --vanilla 04_code/R/m03_run_gse80178_core_v3.R \
  03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar \
  04_code/configs/M03_GSE80178_sample_manifest_v1.csv \
  04_code/parameter_manifests/M03_WITHIN_STUDY_EFFECTS_primary_parameters_v2.json \
  outputs/M03_primary_all12
```

Targeted n=11 quality-control sensitivity profile (GSM2114233 omitted; the all-12 analysis remains primary):

```bash
Rscript --vanilla 04_code/R/m03_run_gse80178_core_v3.R \
  03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar \
  04_code/configs/M03_GSE80178_sample_manifest_sensitivity_exclude_GSM2114233_v1.csv \
  04_code/parameter_manifests/M03_WITHIN_STUDY_EFFECTS_sensitivity_exclude_GSM2114233_parameters_v2.json \
  outputs/M03_sensitivity_n11
```

## 4. Naive-versus-aware sensitivity

```bash
Rscript --vanilla 04_code/R/m04_run_naive_vs_aware_sensitivity_v1.R \
  03_data/raw_external_READ_ONLY/GSE68183/GSE68183_RAW.tar \
  03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar \
  04_code/parameter_manifests/M04_NAIVE_VS_AWARE_SENSITIVITY_parameters_v1.json \
  outputs/M04_naive_vs_aware
```

## 5. Historical single-study robustness synthesis

This step reproduces the pre-M09 evidence-boundary object from accepted GSE80178 results. It is retained for release history and is not the current two-study robustness result.

```bash
python 04_code/Python/m05_run_robustness_synthesis_v1.py \
  04_code/parameter_manifests/M05_ROBUSTNESS_SYNTHESIS_parameters_v1.json \
  outputs/M05_robustness
```

## 6. GSE134431 independent DFU-versus-DFS validation

Download the official RPKM workbook and verify the location and SHA-256 documented in `DATA_ACCESS.md`. The command below reproduces the 13-versus-8 primary analysis, the joint overlap-31 exclusion sensitivity (GSM3946488 and GSM3946502), and the effect-level comparison with accepted GSE80178 DFU-versus-DFS results.

```bash
Rscript --vanilla validation/GSE134431_DFU_vs_DFS/code/analyze_gse134431_dfu_vs_dfs.R \
  . \
  validation/GSE134431_DFU_vs_DFS/config/analysis_parameters.json \
  outputs/GSE134431_DFU_vs_DFS
```

The script does not use GSE80178 DFU-versus-NFS results and does not perform pathway enrichment.

## 7. Supporting GSE165816 single-cell analysis

Convert the 14 public count matrices to the recorded sparse representation:

```bash
python 04_code/Python/m07_convert_full_core_to_sparse_mtx_v1.py \
  --project-root . \
  --library-manifest 04_code/configs/M07_full_core_foot_libraries_v1.csv \
  --output-dir outputs/M07_sparse
```

Run the participant-level analysis:

```bash
Rscript --vanilla 04_code/R/m07_run_full_core_analysis_v1.R \
  . \
  outputs/M07_sparse \
  04_code/configs/M07_full_core_foot_libraries_v1.csv \
  05_analysis_steps/M07_SINGLE_CELL_CONTEXT/preflight/M07_SOURCE_LINKED_ANNOTATION_DICTIONARY_v1_20260826/M07_PRIMARY_FOOT_ANNOTATION_DICTIONARY_v1.csv \
  04_code/parameter_manifests/M07_SINGLE_CELL_CONTEXT_full_core_parameters_v1.json \
  outputs/M07_single_cell
```

## 8. Historical Scientific Reports v2.0 figures and supplementary tables

This historical command rebuilds the superseded pre-correction figures. Use the correction commands above for current Figures 1, 3, 4 and S1. Figure 2 is unchanged:

```bash
python 04_code/Python/build_scientific_reports_v2_figures.py \
  --repository-root . \
  --output-dir outputs/scientific_reports_v2_figures
```

The historical S5 table is `supplementary_tables/Supplementary_Table_S5_GSE134431_Cross_Study_Robustness_v2.0.csv.gz`; the corrected table is `supplementary_tables/Supplementary_Table_S5_Platform2_Correction.csv.gz`. Historical S1-S4 tables remain in place; their M09-affected rows were updated directly from accepted interfaces. No post-hoc pathway table is generated.
