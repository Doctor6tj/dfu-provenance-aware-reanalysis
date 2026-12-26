# Data sources and counting units

- [GSE68183](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68183) — six intact skin profiles also present in GSE80178
- [GSE80178](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80178) — six ulcer arrays, three intact diabetic and three intact nondiabetic foot skin arrays
- [GSE134431](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134431) — the submitted RPKM workbook, 13 ulcers and eight diabetic foot skin controls
- [GSE143735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143735) — nonulcerated forearm tissue, context only
- [GSE199939](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199939) — the study reports wound biopsies, but individual public fields do not establish ulcer status for each record. Context only
- [GSE165816](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165816) — 14 eligible foot tissue libraries from 11 participants. See the foot sample column (Sheet1, column P) of 41467_2021_27801_MOESM4_ESM.xlsx in the [source study](https://doi.org/10.1038/s41467-021-27801-8) for participant linkage.

The raw deposits are external. Use the archive_files working folder described in RUN_ORDER.md. Preserve the original compression.

- Place GSE80178_RAW.tar and GSE68183_RAW.tar in archive_files/03_data/raw_external_READ_ONLY/GSE80178/ and archive_files/03_data/raw_external_READ_ONLY/GSE68183/ respectively.
- Place the workbook raw/GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx at that path relative to this supplement. The workbook and sample-list digests are in data/analysis_parameters.json. The worksheet and sample names are checked by code/rna.R.
- For GSE165816 place the 14 compressed CSV count files at the paths specified in archive_files/04_code/configs/M07_full_core_foot_libraries_v1.csv, relative to archive_files. The manifest gives individual file digests. Participant suffixes in Table S2 have the same numeric values as in the source aliases.

Table S2 preserves 127 accessions. Six duplicate measurements reduce this count to 121. Grouping 54 single-cell libraries by 27 contributors leaves 94 analytic units. This total cannot be interpreted as a count of distinct individuals. No participant linkage across the bulk studies has been inferred.

## Source details

For [GSE199939](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199939), the GEO fields sheet in Table S3 reproduces the titles, source names, tissue and disease annotations in the series matrix and MINiML family file. The tissue and disease fields do not specify ulcer status for each individual specimen.

The [GSE165816 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8748704/) defines the 18-gene set in its Methods. Its supplementary file numbering varies across descriptions. Table S2 uses the identifiers in the actual file names 41467_2021_27801_MOESM4_ESM.xlsx through 41467_2021_27801_MOESM7_ESM.xlsx. The printed PLA2GA was interpreted as PLA2G2A in line with the Results and cells B72, B24 and B62 of Sheet1 in MOESM5, MOESM6 and MOESM7, respectively. HIF1A, TNFAIP6 and IL6 come from the published gene list and do not occur in those three marker files. Eleven of the 18 genes also contribute to the HE annotation. The foot libraries sheet records signature rows absent in individual input matrices before alignment to the union of gene names.

## Additional inputs and results

The GEO series matrix titles, contributors, public and update dates, full URLs and file hashes appear in supplementary_tables/Table_S3_GEO_sources.csv. Dates refer to the archived series records. They do not identify specimen collection dates. The two tar archives and the RNA workbook are sufficient for the additional fits in RUN_ORDER.md. Distributed tables contain derived results only. Corresponding software version and sensitivity decisions are documented in RUN_ORDER.md and SENSITIVITY_PLAN.md.

## GEO metadata and RNA analysis input

Table S3 distinguishes the archived series matrix from a later download of the same URL. Both gzip and decompressed SHA-256 digests are listed. In GSE134431 the only change in the decompressed matrix was the instrument label on the 21 samples, from Illumina NextSeq 500 to NextSeq 500. Replacing that phrase in the archived instrument row makes the full text byte-identical. Sample accessions, labels and groups were unchanged.

The [RPKM workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE134nnn/GSE134431/suppl/GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx) is a separate file. Its SHA-256 digest on repeat download matched the analysis input recorded in data/analysis_parameters.json. The series matrix does not supply the expression values used in either fit.

## Gene-level results for Supplementary Table S4

Supplementary Data is a separate archive of the previously fitted estimates. There is one CSV named after each omitted accession. Use index.csv in that archive to match the files to Table S4 and confirm the digests of the uncompressed CSV files. Estimates, moderated t statistics and raw and BH-adjusted P values are supplied for all four contrasts in each omission. The same CSV files are available in compressed form under data/array_omission_fits in the accompanying repository source. The earlier public tag does not contain these data.
