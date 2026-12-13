# Reproducing the figures and checking the results

Start in the extracted supplement. Install Python and the packages in requirements.txt. The reference environment used Python 3.12.10, Windows, Arial, system Cairo, R 4.5.3 on PATH with Cairo support and the packages in plotting_versions.csv. The supplementary figure uses the Windows graphics device for layout. Font substitutions can change the appearance. Use a new output directory for each command.

## Figures and checks using the supplied tables

```text
python code/check_evidence.py
python draw.py new_figures
```

The first command verifies counts, dates, the design rank, number matches, comparator membership, signed estimates, exclusions and participant denominators. The second draws Figures 1–4 and S1 from the supplied inputs without fitting any models. Figure 1 reads a structured layout. Figure 2 uses control identities. Figures 3 and 4 use saved estimates and summaries. S1 uses the saved UMAP coordinates and category tables.

To reconstruct the comparison from saved estimates, use the command below from the supplement root. This requires only R. The indicator in column V of Table S5 denotes numerical agreement. Its definition is unchanged from the arithmetic part of the archived comparison. It carries no claim of independent replication.

```text
Rscript --vanilla code/compare.R data/array_primary_DFS.tsv.gz data/rna_primary.csv.gz data/rna_overlap31_sensitivity.csv.gz new_comparison
```

## Optional analysis from original public data

Full processing requires the external deposits in DATA_ACCESS.md and a local Git clone containing the [archived commit](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7). Replace LOCAL_CLONE with the local clone directory. The extractor reads objects directly from that commit. It uses path fingerprints and SHA-256 checksums in data/archive_inputs.csv. For text dependencies originally stored with Windows line endings it restores those endings only when the full digest agrees. It leaves the clone unchanged. Archive paths are retained for compatibility with the original scripts.

```text
python code/prepare_sources.py LOCAL_CLONE archive_files
```

Once source data are in place, verify the decompressed bytes and header dates in both archives.

```text
python code/check_evidence.py archive_files/03_data/raw_external_READ_ONLY
```

For the array and single-cell workflows change into archive_files. Create the parent folder outputs if needed. The first two calls use Human Gene 2.0 ST for the primary and exclusion analyses. The third uses the archived corrected effect tables and control arrays. The last two convert the count matrices and fit participant-level models.

```text
Rscript --vanilla 04_code/R/m03_run_gse80178_platform2_correction_v1.R 03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar 04_code/configs/M03_GSE80178_sample_manifest_v1.csv 04_code/parameter_manifests/M03_PLATFORM2_CORRECTION_primary_v1.json outputs/platform2_primary
Rscript --vanilla 04_code/R/m03_run_gse80178_platform2_correction_v1.R 03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar 04_code/configs/M03_GSE80178_sample_manifest_sensitivity_exclude_GSM2114233_v1.csv 04_code/parameter_manifests/M03_PLATFORM2_CORRECTION_sensitivity_exclude_GSM2114233_v1.json outputs/platform2_sensitivity
Rscript --vanilla 04_code/R/m04_run_platform2_correction_v1.R 03_data/raw_external_READ_ONLY/GSE68183/GSE68183_RAW.tar 03_data/raw_external_READ_ONLY/GSE80178/GSE80178_RAW.tar 04_code/parameter_manifests/M04_PLATFORM2_CORRECTION_v1.json outputs/platform2_reuse
python 04_code/Python/m07_convert_full_core_to_sparse_mtx_v1.py --project-root . --library-manifest 04_code/configs/M07_full_core_foot_libraries_v1.csv --output-dir outputs/M07_sparse
Rscript --vanilla 04_code/R/m07_run_full_core_analysis_v1.R . outputs/M07_sparse 04_code/configs/M07_full_core_foot_libraries_v1.csv 05_analysis_steps/M07_SINGLE_CELL_CONTEXT/preflight/M07_SOURCE_LINKED_ANNOTATION_DICTIONARY_v1_20260826/M07_PRIMARY_FOOT_ANNOTATION_DICTIONARY_v1.csv 04_code/parameter_manifests/M07_SINGLE_CELL_CONTEXT_full_core_parameters_v1.json outputs/M07_single_cell
```

Use oligo 1.74.0, pd.hugene.2.0.st 3.14.1, hugene20sttranscriptcluster.db 8.8.0, limma 3.66.0, Biobase, AnnotationDbi, jsonlite, statmod and digest for arrays. Single-cell processing uses Matrix, SingleCellExperiment, scuttle, scDblFinder, Seurat, SeuratObject, SummarizedExperiment, BiocParallel, ggplot2, jsonlite and edgeR. See Methods and the extracted parameter files for versions, seeds and thresholds.

Return to the supplement root. Use the RNA software versions in data/analysis_parameters.json and statmod. These commands fit the two GSE134431 models and compare only DFU minus DFS across platforms.

```text
Rscript --vanilla code/rna.R . data/analysis_parameters.json new_rna
Rscript --vanilla code/compare.R archive_files/outputs/platform2_primary/M03_gene_effects_DFU_vs_DFS.tsv.gz new_rna/gse134431_gene_effects_primary.csv.gz new_rna/gse134431_gene_effects_overlap31_sensitivity.csv.gz new_comparison_from_raw
```

The figure inputs are fixed exports. Reprocessing does not overwrite them. Compare regenerated estimates by Entrez identifier and group before using any replacements. Participant linkage and source-paper interpretations require the cited source records and cannot be established by software alone.
