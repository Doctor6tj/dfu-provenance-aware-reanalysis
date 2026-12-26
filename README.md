# Control reuse and scan dates limit evidence for replication in diabetic foot ulcer transcriptomics

[Version v2.2.0](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/releases/tag/v2.2.0) · [Earlier release v2.1.0](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/v2.1.0) · [Figures](figures/) · [Tables](supplementary_tables/) · [GSE134431](validation/GSE134431_DFU_vs_DFS/) · [Reproduction instructions](RUN_ORDER.md) · [Data access](DATA_ACCESS.md)

Six control measurements appear twice in public microarray records. In GSE80178, all ulcer arrays were scanned on 22 March 2013 and all controls on 9 August 2013. The two groups cannot be compared independently of scan date. Five ulcer numbers recur across the array and RNA sequencing studies, but the records do not establish whether the same people contributed tissue. Agreement in expression direction therefore leaves independent replication unconfirmed.

## What the comparisons show

- **Control reuse.** The 18 records in GSE68183 and GSE80178 represent 12 distinct arrays. Each of the six control files has an identical decompressed counterpart. [Table S1](supplementary_tables/Table_S1_Control_pairs.csv) lists the pairs.
- **Choice of control.** Across 26,015 genes, 7,512 met the adjusted P threshold for ulcers versus nonulcerated diabetic foot skin (DFS) and 9,457 for ulcers versus nondiabetic foot skin (NFS). With an equally weighted reference, 12,509 met the threshold. Among the 2,434 that met only the pooled threshold, both separate estimates were positive for 1,662 and negative for 772. [Figure 3](figures/Figure_3.pdf) and [Table S4](supplementary_tables/Table_S4_Pooled_directions.csv) show the comparisons.
- **RNA sequencing.** GSE134431 included 13 ulcers and 8 DFS specimens. Of 26,107 genes, 4,976 had Benjamini–Hochberg (BH) adjusted P below 0.05. Excluding GSM3946488 and GSM3946502 together left 12 ulcers and 7 controls, with 4,995 genes below the threshold. The exclusion addresses the two records labelled 31. It does not resolve donor overlap.

## Agreement between platforms

Only the ulcer versus DFS comparison entered this analysis. Each study retained its own BH adjustment. The array results use Human Gene 2.0 ST. The studies share a tissue label, but the clinical groups may differ. No pathway enrichment was performed.

| Measure | Genes |
| --- | ---: |
| Shared Entrez identifiers | 22,318 |
| Nonzero estimates on both platforms | 20,112 |
| Matching nonzero signs | 11,182 (55.6%) |
| Significant in both primary analyses | 1,860 |
| Opposite directions among the 1,860 | 364 |
| Same direction in both and after joint exclusion | 1,496 |
| Also significant after joint exclusion | 1,336 |
| Retained direction only after joint exclusion | 160 |

Direction agreed for 55.6% of nonzero pairs and for 80.4% of the 1,860 genes meeting both primary thresholds. All 1,496 concordant genes retained their RNA direction after the joint exclusion. Of these, 1,336 retained RNA significance. Separate BH adjustments do not control the false discovery rate for replication claims. See [Figure 4](figures/Figure_4.pdf) and [Table S5 definitions](supplementary_tables/Table_S5_Definitions.csv).

### Expression and sample selection

Restricting the original estimates to the expression-filtered set gave agreement for 1,274 of 1,307 genes meeting both thresholds (97.5%). After refitting, the counts were 1,284 of 1,320 without a trend and 1,311 of 1,346 with a trend. The proportion had already increased before refitting. See [Figure S2](figures/FigureS2.pdf), [Figure S3](figures/FigureS3.pdf) and [Table S5](supplementary_tables/Table_S5_Filter_comparison.csv).

Omitting one array at a time preserved all 1,496 array directions. Only 788 genes met every numerical criterion in all 12 fits. Counts across the full gene set ranged from 928 to 1,837. Omitting GSM2114232 gave 1,837 and omitting GSM2114233 gave 1,285. The fits share samples and every omission retains the scan-date imbalance. See the [post hoc checks](SENSITIVITY_PLAN.md), [agreement counts](supplementary_tables/Table_S4_Agreement_retention.csv) and [gene-level results for all 48 contrasts](data/array_omission_fits/README.md).

## Healing outcomes

The GSE165816 analysis addresses a separate question. Fourteen foot tissue libraries represented 11 participants with 12-week outcomes. Eight categories met modelling criteria. None of 65,624 tests passed global BH correction at 0.05. The smallest adjusted P was 0.309. Only two nonhealers qualified for the healing-associated fibroblast comparison, below the minimum of three per group. Eleven signature genes also served as annotation markers. Their [scores](supplementary_tables/Table_S2_Descriptive_scores.csv) are descriptive.

The participant set overlaps with [Huang and Li](https://doi.org/10.1371/journal.pone.0356328). [Figure S1](figures/FigureS1.pdf) and the [eligibility table](supplementary_tables/Table_S2_Model_eligibility.csv) show how the number of eligible participants varies by category.

## Reproducing the outputs

Use [the setup instructions](RUN_ORDER.md) for the Python and R dependencies, Cairo and fonts. From the repository root, verify the saved results and draw all seven figures in a new directory.

~~~sh
python code/check_evidence.py
python code/check_omissions.py
python draw.py new_figures
~~~

The [manuscript map](MANUSCRIPT_CODE_MAP.csv) connects results to scripts and data. The [supplement guide](SUPPLEMENT.md) describes the accompanying archives. The individual omission files are also available [here](data/array_omission_fits/). A source ZIP contains the inputs for plotting. For the original array and single-cell programs, use a full Git clone and follow [the extraction instructions](RUN_ORDER.md).

The [version history](HISTORY.md) documents the platform correction and retained [original programs](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7). [SHA-256 checksums](SHA256SUMS) cover the distributed files. The [MIT license](LICENSE) applies to software. Public data retain their original terms.
