# GSE134431 independent DFU-versus-DFS validation

This directory contains the GSE134431 bulk analysis and its comparison with
GSE80178. The within-cohort GSE134431 results are unchanged. The GSE80178
platform was corrected from Human Gene 1.0 ST to 2.0 ST; see
[`results/platform2_correction`](results/platform2_correction/README.md).

## Design

- Primary comparison: 13 diabetic foot ulcer (DFU) samples versus 8
  nonulcerated diabetic foot-skin (DFS) samples.
- Declared overlap-31 sensitivity: 12 DFU versus 7 DFS after simultaneous
  exclusion of GSM3946488 (DFS31) and GSM3946502 (UM31W4).
- Input expression measure: the official GEO processed RPKM workbook.
- Transformation: `log2(RPKM + 1)` with no additional between-sample
  normalization and no expression-based prefilter.
- Model: limma with a no-intercept DFU/DFS design, DFU minus DFS contrast,
  robust empirical Bayes moderation, and Benjamini-Hochberg correction.
- Threshold: BH FDR below 0.05; no fold-change threshold.

## Result boundary

GSE134431 contained 4,976 primary BH-FDR-significant Entrez genes. The corrected
GSE80178 and GSE134431 DFU-versus-DFS effects share 22,318 unambiguously mapped
Entrez genes, of which 1,496 meet the existing two-study rule.

Pathway robustness was not estimated because no pathway collection had been
prospectively specified for this comparison. No post-hoc pathway enrichment
was performed. GSE80178 DFU-versus-NFS results were not used.

## Contents

- `code/analyze_gse134431_dfu_vs_dfs.R`: public-facing reproduction script.
- `config/analysis_parameters.json`: analysis settings and input identities.
- `config/sample_manifest.csv`: exact 21-sample primary cohort and the two
  jointly excluded sensitivity records.
- `reference/gse80178_dfu_vs_dfs_gene_effects.tsv.gz`: historical GSE80178
  effects from the superseded platform configuration.
- `results/`: GSE134431 primary and sensitivity effects, historical
  cross-study summaries, and the corrected `platform2_correction` comparison.
- `CODE_PROVENANCE.md`: relationship between the public script and the script
  used for the accepted computation.

The official GSE134431 workbook is not redistributed. Download instructions
and its SHA-256 identity are provided in `../../DATA_ACCESS.md`.

The original `results/analysis_summary.json` and `config/analysis_parameters.json` retain their historical cross-study fields (17,986/0); the GSE134431-only effects remain valid. Use `results/platform2_correction/` for the corrected cross-study comparison.
