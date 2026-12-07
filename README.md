# How sample provenance, comparator choice, and inferential units alter conclusions from public diabetic foot ulcer transcriptomics

This repository contains the analysis code, provenance tables, participant/sample interfaces, figure sources, and machine-readable results for an empirical methodological reanalysis of six public diabetic foot ulcer (DFU) and related skin transcriptomic series.

## Platform correction

The GSE80178 and GSE68183 CEL files are Human Gene 2.0 ST arrays. An earlier release incorrectly used Human Gene 1.0 ST platform and annotation packages. The revised analysis uses the 2.0 ST design and annotation. Historical files are retained for provenance and must not be used as current effect estimates. See [the correction record](validation/GSE134431_DFU_vs_DFS/results/platform2_correction/README.md) for methods, reproducibility and limitations.

The study evaluates how three upstream analytical decisions change the apparent evidence base:

1. counting accession records versus resolving exact source-object reuse;
2. pooling biologically distinct intact-skin comparators versus retaining separate estimands; and
3. treating cells or libraries as observations versus preserving participants as the inferential unit.

## Main interpretive boundary

Six GSE68183 control profiles were exact complete-byte SHA-256 matches to six GSE80178 control profiles and therefore did not constitute an independent validation dataset. With the corrected 2.0 ST design, the all-12 GSE80178 analysis identified 7,512 DFU-versus-DFS and 9,457 DFU-versus-NFS genes at Benjamini–Hochberg (BH) FDR below 0.05, among 26,015 mapped genes. A separate sensitivity analysis excludes GSM2114233, the array selected under the earlier platform configuration.

GSE134431 provides a second independent, compatible bulk DFU-versus-diabetic foot skin (DFS) comparison. Its primary cohort contains 13 DFU and 8 DFS samples; the declared overlap-31 sensitivity simultaneously excludes GSM3946488 and GSM3946502, leaving 12 DFU and 7 DFS samples. The GSE134431 primary analysis identified 4,976 genes at BH FDR below 0.05.

The corrected GSE80178 and GSE134431 DFU-versus-DFS effects shared 22,318 unambiguously mapped Entrez genes. Under the existing two-study rule, 1,496 genes met all requirements. Pathway robustness was not estimated and no post-hoc pathway collection selection or enrichment was performed. GSE80178 DFU-versus-nondiabetic foot skin (NFS) remains a separate estimand and was not mixed with GSE134431.

In the supporting participant-level single-cell analysis, 14 foot-skin libraries from 11 participants yielded 65,624 eligible gene-by-cell-type tests. No association passed the global BH correction (minimum global FDR 0.309). This analysis provides healing-outcome context and is not an independent replication of the bulk ulcer-versus-intact-skin contrasts.

## Evidence-status conventions

- **Within-study association:** evaluated separately within GSE80178 and GSE134431.
- **Sensitivity evidence:** results dependent on the targeted GSE80178 GSM2114233 exclusion, the GSE80178 pooled DFS/NFS comparator, or the declared GSE134431 overlap-31 joint exclusion.
- **Cross-study robustness:** requires GSE80178 and GSE134431 primary BH FDR below 0.05, the same nonzero primary log-fold-change sign, and preservation of that GSE134431 direction in the overlap-31 sensitivity.
- **Supporting context:** participant-level GSE165816 healing-outcome analysis.
- **Pathway robustness not estimated:** no prospectively specified pathway collection was available for this comparison; no post-hoc enrichment was performed.

## Dataset roles

| GEO series | Role in this release | Quantitative boundary |
|---|---|---|
| GSE68183 | Provenance-alias source only | Its six control objects duplicate six GSE80178 controls and are never counted as independent validation |
| GSE80178 | Core within-study bulk analysis and first DFU-versus-DFS study | DFU versus DFS and DFU versus NFS are modeled separately |
| GSE134431 | Independent bulk DFU-versus-DFS validation | 13 DFU versus 8 DFS primary analysis; 12 versus 7 overlap-31 sensitivity; effect-level comparison only, with no raw-expression pooling |
| GSE143735 | Systemic intact-skin context | Forearm skin is not treated as a local DFU comparator |
| GSE199939 | Context only | Excluded from the quantitative core because specimen-level ulcer status was unresolved |
| GSE165816 | Supporting participant-level single-cell analysis | Fourteen foot-skin libraries from 11 participants; healer versus nonhealer is not a replication of the bulk contrast |

## Repository contents

- `04_code/Python` and `04_code/R`: curated scientific entry points and required helpers.
- `04_code/configs` and `04_code/parameter_manifests`: archived sample, comparator, and model settings.
- `04_code/environments`: captured package versions from the accepted computations.
- `06_locked_results`: historical accepted interfaces and compact source data needed for downstream reproduction.
- `validation/GSE134431_DFU_vs_DFS`: public M09 code, parameters, sample manifest, reference effects, and necessary result objects.
- `figures`: current submission-facing figures plus clearly identified historical figure versions.
- `supplementary_tables`: submission-facing machine-readable tables, including the GSE134431 cross-study table (S5).
- `provenance`: public-release transformations, consistency checks, and execution-to-public-code mapping.

Raw GEO files, private execution archives, trial scripts, repeated internal checks, and manuscript author information are intentionally not included.

## Reproduction routes

1. **Fast manuscript-object reproduction.** Use the accepted compact source objects already included to rebuild the v2.0 figures and inspect the supplied supplementary tables without repeating raw-data preprocessing.
2. **Full scientific reproduction.** Download the GEO raw or supplementary files described in [DATA_ACCESS.md](DATA_ACCESS.md), recreate the documented directory layout, and follow [RUN_ORDER.md](RUN_ORDER.md).

The scientific entry points refuse to overwrite an existing output directory. The GSE134431 public script verifies the identity of every declared input before analysis. Its parameters are fixed in `validation/GSE134431_DFU_vs_DFS/config/analysis_parameters.json`.

## Software

- Python 3.12 was used for provenance, harmonization, sparse conversion, robustness synthesis, figures, and tables.
- R 4.5.3 was used for bulk microarray, bulk RNA-seq validation, and single-cell analysis.
- Python dependencies are listed in `requirements-python.txt`.
- R package versions are listed in `requirements-r.txt` and the module-specific environment captures.

## Traceability

`MANUSCRIPT_CODE_MAP.csv` maps manuscript objects to public scripts and their accepted source computations. Semantic renaming and path-only public-release edits are described in `provenance/PUBLIC_RELEASE_TRANSFORMATIONS.md`. Scientific settings, comparison directions, thresholds, and declared exclusions were not altered during public curation.

## Data and code availability

All expression data are public through NCBI GEO. Raw data are not redistributed here. Code and accepted source objects are publicly available in this repository under the MIT License.

## Citation

DFU provenance-aware reanalysis [software]. GitHub. 2026.
https://github.com/Doctor6tj/dfu-provenance-aware-reanalysis

Associated manuscript:

Junjun Liu, Yingqian Wang, and Weichang Shen. *How sample provenance, comparator choice, and inferential units alter conclusions from public diabetic foot ulcer transcriptomics: an empirical methodological reanalysis.*

## License

Source code in this repository is released under the [MIT License](LICENSE). Public GEO data and derived manuscript figures and tables remain subject to applicable source and journal terms.
