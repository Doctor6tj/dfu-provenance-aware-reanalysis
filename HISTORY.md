# Version history

## v2.2.0

The primary comparisons, gene mapping and statistical thresholds remain unchanged. The supplementary analyses include twelve single-array omissions, two control-only fits and filtered RNA models with and without a variance trend. These are post hoc checks. Table S4 separates sign retention from threshold membership. Table S5 distinguishes restricting the original results from refitting. Table S3 identifies the expression workbook separately from the series matrix and records the instrument label change.

Table 1B now labels the dated measurements as arrays. The downloadable tables include all four contrasts for each omitted array. Figure 3a compares control accessions with distinct control files. Figure 4 reports the background proportion of matching signs. The three supplementary figures cover the healing analysis, expression diagnostics and sensitivity checks. Earlier versions remain available at their original commits.

## v2.1.0

Release v2.1.0 separates evidence of identical array files from unresolved participant linkage across platforms. The findings use Human Gene 2.0 ST. The RNA models, exclusions, array estimates, participant-level models and statistical thresholds are unchanged from the corrected analysis. No new model was fitted for this release.

The revised interpretation accounts for the coincidence of scan day with tissue group. The indicator in column V of Table S5 is now named meets_numerical_criteria. It requires two primary adjusted P values below 0.05 and matching nonzero directions including the RNA exclusion analysis. The sensitivity P value is reported separately. The revised conclusion does not assume that donors are independent.

All earlier code, results, figures and interfaces are preserved together at [the full prior snapshot](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7). The archived version includes earlier interpretations, intermediate analyses and old software paths. Use that snapshot for historical reproduction only. The [source extractor](code/prepare_sources.py) retrieves the dependencies required by the current workflow from that exact commit and verifies their digests. A GitHub source ZIP alone does not contain the Git history. It suffices for the figures and checks on the supplied tables.

## Earlier analyses

- [Corrected array calculations](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7/05_analysis_steps/M03_PLATFORM2_CORRECTION) used the platform and annotation identified by the Human Gene 2.0 ST file headers.
- [RNA series and archived comparisons](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7/validation/GSE134431_DFU_vs_DFS) retain earlier column names and assumptions. Use [the current study description](validation/GSE134431_DFU_vs_DFS/) and [current tables](supplementary_tables/) for interpretation.
- [Earlier result objects](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7/06_locked_results) and [earlier figures](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7/figures) preserve their original identifiers. The historical Human Gene 1.0 ST configuration has been superseded.
