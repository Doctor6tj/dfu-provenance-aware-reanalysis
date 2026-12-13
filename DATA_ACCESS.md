# Data sources and counting units

- [GSE68183](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68183) — six intact skin profiles also present in GSE80178
- [GSE80178](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80178) — six ulcer arrays, three intact diabetic and three intact nondiabetic foot skin arrays
- [GSE134431](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134431) — the submitted RPKM workbook, 13 ulcers and eight diabetic foot skin controls
- [GSE143735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143735) — nonulcerated forearm tissue, context only
- [GSE199939](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199939) — the study reports wound biopsies, but individual public fields do not establish ulcer status for each record. Context only
- [GSE165816](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165816) — 14 eligible foot tissue libraries from 11 participants. See Supplementary Data 4 of the [source study](https://doi.org/10.1038/s41467-021-27801-8) for participant linkage

The raw deposits are external. Use the archive_files working folder described in RUN_ORDER.md. Preserve the original compression.

- Place GSE80178_RAW.tar and GSE68183_RAW.tar in archive_files/03_data/raw_external_READ_ONLY/GSE80178/ and archive_files/03_data/raw_external_READ_ONLY/GSE68183/ respectively.
- Place the workbook raw/GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx at that path relative to this supplement. The workbook and sample-list digests are in data/analysis_parameters.json. The worksheet and sample names are checked by code/rna.R.
- For GSE165816 place the 14 compressed CSV count files at the paths specified in archive_files/04_code/configs/M07_full_core_foot_libraries_v1.csv, relative to archive_files. The manifest gives individual file digests. Participant suffixes in Table S2 have the same numeric values as in the source aliases.

Table S2 preserves 127 accessions. Six duplicate measurements reduce this count to 121. Grouping 54 single-cell libraries by 27 contributors leaves 94 analytic units. This total cannot be interpreted as a count of distinct individuals. No participant linkage across the bulk studies has been inferred.
