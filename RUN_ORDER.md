# Reproducing the figures and checking the results

Start in the extracted supplement. Install Python and the packages in requirements.txt. The reference environment used Python 3.12.10, Windows, Arial, system Cairo, R 4.5.3 on PATH with Cairo support and the packages in plotting_versions.csv. Supplementary Figure S1 uses the Windows graphics device for layout, scales 1.4.0, ragg 1.5.2 and R.utils 2.13.0. Reading the compressed coordinates with data.table requires R.utils >= 2.13.0. Install the packages in plotting_versions.csv before drawing. grid is bundled with R. Font substitutions can change the appearance. Use a new output directory for each command.

## Figures and checks using the supplied tables

```text
python code/check_evidence.py
python draw.py new_figures
```

The first command verifies counts, dates, the design rank, number matches, comparator membership, signed estimates, exclusions and participant denominators. The second draws Figures 1–4, S1, S2 and S3 from the supplied inputs without fitting any models. Figure 1 reads a structured layout. Figure 2 uses control identities. Figures 3 and 4 use saved estimates and summaries. S1 uses the saved UMAP coordinates and category tables. S2 uses the sample and variance summaries in Table S5.

The check also reads the three original array contrast tables by Entrez identifier. Of the 2,434 genes that met the adjusted P threshold only with pooled controls, 1,662 had positive and 772 had negative ulcer differences in both separate contrasts. The pooled estimate is the mean of the two differences. With six ulcers and three controls in each group, its model-based standard error is √(2/3) times that of either separate estimate. The three BH thresholds apply to separately adjusted P values. This is a post hoc description of stored estimates.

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

The historical M04 field `naive_only_threshold_finding` counts genes that met the pooled threshold and missed at least one separate threshold (5,763 with all arrays and 5,272 without GSM2114233). In Table S4 and Fig. 3, a gene counted as pooled only if it met the pooled threshold and missed **both** separate thresholds (2,434 and 2,415, respectively). To reproduce these counts, select the rows with DFS = FALSE, NFS = FALSE and pooled = TRUE in the Array threshold counts sheet of Table S4.

Use oligo 1.74.0, pd.hugene.2.0.st 3.14.1, hugene20sttranscriptcluster.db 8.8.0, limma 3.66.0, Biobase, AnnotationDbi, jsonlite, statmod and digest for arrays. Single-cell processing uses Matrix, SingleCellExperiment, scuttle, scDblFinder, Seurat, SeuratObject, SummarizedExperiment, BiocParallel, ggplot2, jsonlite and edgeR. See Methods and the extracted parameter files for versions, seeds and thresholds.

Return to the supplement root. Use the RNA software versions in data/analysis_parameters.json and statmod. These commands fit the two GSE134431 models and compare only DFU minus DFS across platforms.

```text
Rscript --vanilla code/rna.R . data/analysis_parameters.json new_rna
Rscript --vanilla code/compare.R archive_files/outputs/platform2_primary/M03_gene_effects_DFU_vs_DFS.tsv.gz new_rna/gse134431_gene_effects_primary.csv.gz new_rna/gse134431_gene_effects_overlap31_sensitivity.csv.gz new_comparison_from_raw
```

The figure inputs are fixed exports. Reprocessing does not overwrite them. Compare regenerated estimates by Entrez identifier and group before using any replacements. Participant linkage and source-paper interpretations require the cited source records and cannot be established by software alone.

## Additional checks

From the supplement root, reconstruct the descriptive comparisons without refitting a model.

~~~text
python code/compare_checks.py new_checks
~~~

The first output reproduces the Additional checks sheet of Table S5. The second lists membership before and after the substitution of the previously calculated array exclusion results by Entrez identifier. Compare uncompressed values because gzip timestamps may differ.

After obtaining the RNA workbook and the primary corrected array expression matrix as described above, reconstruct the sample and gene summaries for Figure S2 with the RNA dependencies listed in data/analysis_parameters.json.

~~~text
Rscript --vanilla code/diagnostics.R . raw/GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx archive_files/outputs/platform2_primary/M03_gene_expression_matrix_log2.tsv.gz new_diagnostics
~~~

The RNA mapping, sample quantiles and residual variance tables match the corresponding worksheets in Table S5. Variance is computed before moderation about the group means. The summary intervals and the split at 1 were selected retrospectively. No model is optimised against these summaries.

For complete primary and sensitivity test statistics see data/array_primary_DFS.tsv.gz, the parallel NFS and pooled tables, data/array_sensitivity_DFS.tsv.gz and its NFS and pooled counterparts, data/rna_primary.csv.gz, data/rna_overlap31_sensitivity.csv.gz and data/cell_tests.csv.gz. The intact-skin diagnostic is in data/array_primary_DFS_vs_NFS.tsv.gz and data/array_sensitivity_DFS_vs_NFS.tsv.gz. Full array processing produces M03_gene_effects_DFS_vs_NFS.tsv.gz under each corresponding output directory. The separate control-only comparison is summarised in data/reuse.csv.

Check the origin of the HE-Fibro list using the original publication and workbooks named in DATA_ACCESS.md. Marker assignment and scoring share genes. The score is descriptive and includes profiles below the eligibility thresholds for differential expression.

## Post hoc sensitivity analyses and control reprocessing

Use the two original tar files under RAW_DIR/GSE68183/GSE68183_RAW.tar and RAW_DIR/GSE80178/GSE80178_RAW.tar. Supply the RNA workbook separately. Replace RAW_DIR with the directory containing the two series directories. Start in the extracted supplement. The original fits in data/ are the unchanged reference. All three output directories below must be new. The additional scripts need no Git history.

~~~text
python code/check_evidence.py RAW_DIR
Rscript --vanilla code/arrays.R . RAW_DIR array_fits
Rscript --vanilla code/rna_sensitivity.R . raw/GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx rna_fits
python code/summarise.py array_fits rna_fits comparisons
~~~

Use R 4.5.3 with oligo 1.74.0, Biobase 2.70.0, pd.hugene.2.0.st 3.14.1, hugene20sttranscriptcluster.db 8.8.0, AnnotationDbi 1.72.0, org.Hs.eg.db 3.22.0, limma 3.66.0, statmod, digest, readxl and jsonlite. Expose the platform packages via R_LIBS if they are installed outside the default library. Allow at least 2 GB of temporary disk space. Read SENSITIVITY_PLAN.md before interpretation. These fits do not replace the original adjusted probabilities.

Each omission generates all four contrast families and control-only estimates are generated for each series separately at gene and feature levels. The data directory contains the control gene tables and the DFU-minus-DFS effects and probabilities for all 12 omissions. The full RNA outputs use suffix primary for 21 samples and overlap31_sensitivity for 19. The prefix rna_trend denotes the same filter as rna_filtered plus a variance trend. The filter is fixed across the 21- and 19-sample comparisons. Compare the three CSV outputs to Tables S4 and S5, and compare the uncompressed membership file to data/sensitivity_membership.csv.gz. Rounding in the final digits can vary by platform. Figure S3 uses these tables and is included in draw.py.

With no external path, check_evidence.py checks only the distributed data and summaries. Supplying RAW_DIR also verifies the 18 original array files and header dates. Neither option refits a model.

Among the original 1,496 genes, all retained the original array sign in every omission and 788 met all numerical criteria in every omission. Table S4 gives the frequency distribution. The fits share samples and do not represent independent replications.

The Filter comparison sheet in Table S5 holds eligibility fixed at 12,177 shared genes. Restricting the original results without refitting or readjusting P values gives 1,274 agreements among 1,307 genes meeting both thresholds. After RNA refitting and adjustment across 13,083 eligible genes, these counts are 1,284 of 1,320 without a trend and 1,311 of 1,346 with a trend. This post hoc comparison describes the effect of selection on the observed proportion.

## Optional checks on external inputs

The supplied code and tables take precedence for this analysis. Version v2.2.0 includes these checks. A full clone containing the specified historical commit is needed for the earlier programs. A downloaded snapshot of the latest source may lack these objects. No external archive is needed to draw the seven figures.

After downloading the RNA workbook and 14 compressed foot libraries, run the following from the extracted supplement with openpyxl 3.1.5 installed. RAW_DIR contains the two array directories. COUNT_DIR contains the 14 files named in data/foot_files.csv.

~~~text
python code/check_evidence.py RAW_DIR COUNT_DIR
python code/rna_checks.py raw/GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx
~~~

The first command verifies the actual DAT header dates, scan dates, decompressed CEL files and compressed foot library hashes. The rank calculation covers the full set and every omission. The second checks the workbook digest, the 26,107 mapped gene differences and Table S5 group distributions on the log2(RPKM + 1) scale. The original workbook and series matrix are separate files. No expression model is fitted by these commands.

For the array quality values, use the feature-level metrics and sample correlation matrix from the original corrected 12-array analysis. The summary checks use stored results. Original marker and participant assignments must be checked against the published workbooks.

## Verify the individual array omissions

Supplementary Data contains the original CSV outputs for each of the 12 omissions. Each CSV includes 26,015 genes for each of four contrasts. The filename identifies the omitted accession. The Array omissions sheet in Table S4 lists the corresponding counts. Keep Supplementary_Data.zip beside the extracted code directory or substitute its path below.

~~~text
python code/check_omissions.py ../Supplementary_Data.zip
~~~

From the repository root, the same command without an argument reads the compressed copies under data/array_omission_fits. The check compares the index, the identifiers, each threshold count, pooled-only counts and all DFU-minus-DFS estimates and probabilities against the supplied extract. It does not fit a model or replace figure data.

## Figure software

Figure 1 uses [CairoSVG](https://cairosvg.org/) 2.9.0 and [Cairo](https://cairographics.org/) 1.18.4. Figures 2–4, S2 and S3 use [Matplotlib](https://matplotlib.org/) 3.11.1. Figure S1 uses [ggplot2](https://ggplot2.tidyverse.org/) 4.0.2 and the packages in plotting_versions.csv. The code renders an explicit diagram layout, tabulated estimates or stored cell coordinates. OpenAI Codex assisted with plotting and layout code.
