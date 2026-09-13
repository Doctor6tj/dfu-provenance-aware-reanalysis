# GSE134431 independent DFU-versus-DFS validation

This directory contains the public, submission-facing materials for the
independent GSE134431 bulk validation added for the Scientific Reports v2.0
version of the study.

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

GSE134431 contained 4,976 primary BH-FDR-significant Entrez genes. The primary
GSE134431 effects were compared with the accepted GSE80178 DFU-versus-DFS
effects across 17,986 common, unambiguously mapped Entrez genes. No gene met
the unchanged two-study robustness rule. This is a valid null robustness
result, not evidence that DFU biology is absent.

Pathway robustness was not estimated because no pathway collection had been
prospectively specified for this comparison. No post-hoc pathway enrichment
was performed. GSE80178 DFU-versus-NFS results were not used.

## Contents

- `code/analyze_gse134431_dfu_vs_dfs.R`: public-facing reproduction script.
- `config/analysis_parameters.json`: analysis settings and input identities.
- `config/sample_manifest.csv`: exact 21-sample primary cohort and the two
  jointly excluded sensitivity records.
- `reference/gse80178_dfu_vs_dfs_gene_effects.tsv.gz`: accepted GSE80178
  DFU-versus-DFS gene effects used only for cross-study comparison.
- `results/`: compact primary, sensitivity, and cross-study result objects.
- `CODE_PROVENANCE.md`: relationship between the public script and the script
  used for the accepted computation.

The official GSE134431 workbook is not redistributed. Download instructions
and its SHA-256 identity are provided in `../../DATA_ACCESS.md`.
