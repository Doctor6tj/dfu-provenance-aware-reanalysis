# Control reuse and scan dates limit evidence for replication in diabetic foot ulcer transcriptomics

This supplement contains machine-readable tables, figure data, plotting programs, the RNA analysis and comparison programs, and a utility for obtaining selected dependencies from the earlier [software archive](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7). The archival descriptions of replication and the original array configuration have been superseded. Only Human Gene 2.0 ST results are used here.

Six files recur in the control-only and ulcer array series. Within the array study, scan day coincides with ulcer status. A number shared by two ulcer labels does not establish that a person, specimen or visit is shared. Five numbers match across platforms. Four remain after removing both RNA records labelled 31.

The shared gene set comprises 22,318 Entrez identifiers. The two primary thresholds and direction checks selected 1,496 genes, including 160 that no longer met the RNA significance threshold after exclusion. This is a descriptive intersection. Participant independence is unresolved. Comparison with nondiabetic skin and single-cell analyses of healing answer different questions. No pathway analysis was performed.

Of the 2,434 genes that met the adjusted P threshold only with pooled controls, 1,662 had positive and 772 had negative ulcer differences in both separate contrasts. The pooled estimate is the mean of the two differences. With six ulcers and three controls in each group, its model-based standard error is √(2/3) times that of either separate estimate. The three BH thresholds apply to separately adjusted P values.

See [instructions](RUN_ORDER.md), [data access](DATA_ACCESS.md) and [the manuscript map](MANUSCRIPT_CODE_MAP.csv). The scripts do not need a network connection for figure reproduction or checks of the included estimates. The original public data remain under their respective source terms. The software license applies to code.

[Version v2.2.0](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/releases/tag/v2.2.0) contains the code and tables supplied here. Compared with v2.1.0, this supplement updates Figures 2–4 and S1, adds S2 and S3 and includes source-level checks, a group-blind RNA filter, moderated fits with and without a variance trend, and all single-array omissions. The primary estimates and original exclusion analyses are unchanged. The figure PDFs are supplied separately with the manuscript. Draw them from these inputs using draw.py.

## Additional sensitivity analyses

In the primary comparison, 363 of 364 opposite signs were higher on arrays and lower in RNA. Of the 364, 353 had mean RNA log2(RPKM + 1) at most 1. After filtering on expression in at least three samples, 1,284 of 1,320 genes passing both thresholds agreed. Adding a mean–variance trend gave 1,311 of 1,346. The filtered analyses shared 12,177 genes across platforms, compared with 22,318 originally.

With unfiltered RNA, the agreement count ranged from 928 to 1,837 across 12 single-array omissions. Omitting GSM2114232 yielded 1,837 and omitting GSM2114233 yielded 1,285. These are post hoc checks. Sample selection, normalisation and precision change together. See the [analysis plan](SENSITIVITY_PLAN.md), [counts](supplementary_tables/Table_S5_Sensitivity.csv), [direction strata](supplementary_tables/Table_S5_Directions.csv) and [commands](RUN_ORDER.md).

Among the original 1,496 genes, all retained the original array sign in every omission and 788 met all numerical criteria in every omission. Table S4 gives the frequency distribution. The fits share samples and do not represent independent replications.

The Filter comparison sheet in Table S5 holds eligibility fixed at 12,177 shared genes. Restricting the original results without refitting or readjusting P values gives 1,274 agreements among 1,307 genes meeting both thresholds. After RNA refitting and adjustment across 13,083 eligible genes, these counts are 1,284 of 1,320 without a trend and 1,311 of 1,346 with a trend. This post hoc comparison describes the effect of selection on the observed proportion.

## Supplementary Data

The separate Supplementary_Data.zip file provides gene-level results for all 48 contrast families in the single-array omissions. The plotting extract in this code package contains the DFU-minus-DFS subset. See [instructions](RUN_ORDER.md) for the verification command and figure software.
