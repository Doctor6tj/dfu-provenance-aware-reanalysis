# Control reuse and scan dates limit evidence for replication in diabetic foot ulcer transcriptomics

[Version v2.1.0](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/v2.1.0) · [Figures](figures/) · [Tables](supplementary_tables/) · [GSE134431](validation/GSE134431_DFU_vs_DFS/) · [Reproduction instructions](RUN_ORDER.md) · [Data access](DATA_ACCESS.md)

This repository documents how sample reuse, scan dates and control selection affect the interpretation of six public transcriptomic series on diabetic foot ulcers (DFU). It contains code, aggregate results, public sample labels and the data behind the figures.

## What the records show

- **Shared controls.** Six pairs of control CEL files in GSE68183 and GSE80178 were identical after decompression. The 18 accessions represent 12 distinct arrays. The original investigators reported reuse of previously published controls.
- **Scan dates.** All six ulcer arrays in GSE80178 were scanned on 22 March 2013 and the six intact skin arrays on 9 August 2013. Scan day and ulcer status are inseparable in these data. The effects describe observed group differences.
- **Comparator choice.** Comparing ulcers with nonulcerated diabetic foot skin (DFS) yielded 7,512 genes below the adjusted P threshold of 0.05. The nondiabetic foot skin (NFS) comparison yielded 9,457. Of 12,509 genes below the threshold using equally weighted controls, 2,434 met neither separate threshold. Pooling also changes precision.
- **Participant linkage.** Five ulcer numbers appear in both the array and RNA series. The available records cannot establish whether the studies shared donors or specimens. Joint exclusion of both RNA records labelled 31 leaves four of these number matches.

## Agreement between platforms

The GSE134431 primary comparison included 13 DFU and 8 DFS samples. Of 26,107 genes, 4,976 had Benjamini–Hochberg (BH) adjusted P below 0.05. Excluding GSM3946488 and GSM3946502 together left 12 DFU and 7 DFS samples, with 4,995 significant genes.

Only DFU minus DFS entered the comparison with Human Gene 2.0 ST array estimates. Each primary study retained its own BH adjustment. We kept the NFS comparison separate. No pathway collection was specified in advance and no pathway enrichment was performed.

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

**The 1,496 genes meet numerical criteria for agreement.** Independent replication cannot be established. Separate BH adjustments do not control the false discovery rate for replication claims. See [Table S5 definitions](supplementary_tables/Table_S5_Definitions.csv).

## Healing outcomes

The analysis of GSE165816 addresses a separate question. Fourteen foot tissue libraries represented 11 participants with 12-week outcomes. Eight categories met modelling criteria, with 7 to 11 eligible participants per category. None of 65,624 tests passed global BH correction at 0.05. The smallest adjusted P was 0.309.

## Reproducing the outputs

Install the [Python dependencies](requirements.txt). Figure rendering also uses Windows, Arial, Cairo and [R packages](plotting_versions.csv). From the repository root, check the saved results and draw the figures in a new directory.

~~~sh
python code/check_evidence.py
python draw.py new_figures
~~~

The [manuscript map](MANUSCRIPT_CODE_MAP.csv) connects each output to its inputs and scripts. [Supplementary code](SUPPLEMENT.md) describes the accompanying files. To obtain the original array and single-cell programs, use a full Git clone and the extraction command in [RUN_ORDER.md](RUN_ORDER.md). In a complete clone of this repository the local clone argument can be a single dot.

Earlier files and all historical analyses remain available at the [previous commit](https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis/tree/ff9d28fb9610a0995c05d3fc8592d7de17e85fd7). See [version history](HISTORY.md) for the platform correction and changes in interpretation. [SHA-256 checksums](SHA256SUMS) cover the distributed files. The [MIT license](LICENSE) applies to software. Public data retain the terms of their original sources.
