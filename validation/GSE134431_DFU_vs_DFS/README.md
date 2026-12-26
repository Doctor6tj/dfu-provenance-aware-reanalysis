# GSE134431 · DFU versus nonulcerated diabetic foot skin

This directory retains the study's original public entry point. The word validation in the directory name is historical. Whether the studies shared any participants remains unresolved. Use the current files below.

| Analysis | Ulcers | Diabetic controls | Genes with BH adjusted P below 0.05 |
| --- | ---: | ---: | ---: |
| Primary | 13 | 8 | 4,976 |
| Exclude both records labelled 31 | 12 | 7 | 4,995 |

The second analysis excludes GSM3946488 (DFS31) and GSM3946502 (UM31W4) together. The five cross-study matches on ulcer numbers are 07, 15, 24, 27 and 31. Four remain after the exclusion. Numbers alone cannot link donors, visits or specimens.

## Inputs and programs

- [Sample list](../../data/rna_samples.csv), [model parameters](../../data/analysis_parameters.json) and [data access](../../DATA_ACCESS.md)
- [Within-study models](../../code/rna.R) using log2(RPKM + 1) and the DFU minus DFS contrast
- [Comparison of saved effects](../../code/compare.R) and [check of counts and denominators](../../code/check_evidence.py)
- [Commands](../../RUN_ORDER.md) and [candidate number matches](../../data/label_matches.csv)

## Estimates

- [Primary gene estimates](../../data/rna_primary.csv.gz) and [exclusion estimates](../../data/rna_overlap31_sensitivity.csv.gz)
- [Array estimates for the matching contrast](../../data/array_primary_DFS.tsv.gz)
- [Shared gene table](../../supplementary_tables/Table_S5.csv.gz), [counts](../../supplementary_tables/Table_S5_Counts.csv) and [definitions](../../supplementary_tables/Table_S5_Definitions.csv)

The shared set contains 22,318 Entrez genes. The primary adjusted P thresholds were met on both platforms for 1,860 genes. Of these, 364 differed in direction and 1,496 agreed. All 1,496 retained their sign after exclusion and 1,336 remained significant. Scan day coincides with ulcer status in GSE80178. Directional agreement cannot establish independent replication. Nondiabetic controls were excluded from this comparison. Pathway robustness was not assessed.

[Additional checks](../../supplementary_tables/Table_S5_Additional_checks.csv) describe sensitivity to the array exclusion and dependence on RNA abundance. The 31-pair exclusion was confined to the DFS and UM labels. It did not resolve links involving P2 labels, including DFS21 and P2#21.

## Post hoc checks

The [additional models](../../supplementary_tables/Table_S5_Sensitivity.csv) test 13,083 genes in both the 21-sample and 19-sample RNA fits after the same group-blind filter. The two fits without a trend yielded 2,755 and 2,892 genes at BH < 0.05. With a trend, the counts were 2,775 and 2,904. See the [plan](../../SENSITIVITY_PLAN.md).

The Filter comparison sheet in Table S5 holds eligibility fixed at 12,177 shared genes. Restricting the original results without refitting or readjusting P values gives 1,274 agreements among 1,307 genes meeting both thresholds. After RNA refitting and adjustment across 13,083 eligible genes, these counts are 1,284 of 1,320 without a trend and 1,311 of 1,346 with a trend. This post hoc comparison describes the effect of selection on the observed proportion.
