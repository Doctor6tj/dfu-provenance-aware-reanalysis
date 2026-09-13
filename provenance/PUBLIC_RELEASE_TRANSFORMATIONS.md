# Public-release transformations

The private project retains immutable, byte-exact execution archives. This public repository is a curated downstream derivative. No original project file was overwritten.

Public-release changes were limited to:

1. selecting final scientific entry points and required helpers while excluding trial, repair-history, acceptance, repeated-equivalence, and archive-population scripts;
2. replacing machine-specific executable and library paths with `python`, `Rscript`, relative project paths, or documented command-line arguments;
3. removing legacy local source locations from the public source manifest while preserving public URLs, filenames, sizes, and hashes;
4. giving the final figure code semantic filenames and updating only its internal imports/path references;
5. replacing the internal workbook-tool-dependent GSE165816 participant-map extractor with a public `openpyxl` implementation that produced an equivalent logical table;
6. retaining accepted compact result/source objects needed for tables and figures while excluding raw GEO data and the full private QC archive.

## Scientific Reports v2.0 additions

The v2.0 synchronization added the public GSE134431 DFU-versus-DFS validation module and made the following release-only transformations:

1. copied the accepted GSE80178 DFU-versus-DFS reference effects and compressed accepted GSE134431 primary, overlap-31 sensitivity, and common-Entrez result tables without changing their rows or values;
2. adapted the accepted M09 analysis into a portable R entry point with relative paths, public filenames, explicit input hashes, and output names that do not expose the private execution archive;
3. retained the exact 13-DFU/8-DFS primary cohort, the joint exclusion of GSM3946488 and GSM3946502, the original transformation, mapping, model, multiple-testing threshold, and two-study robustness rule;
4. assembled Figure 1 and Figure 4 after the M09 update, then synchronized the author-approved Scientific Reports v2.0 Figure 3 using accepted public M03/M04 objects; exposed a single public Figure 1 layout specification and retained Figures 2 and S1 byte-for-byte;
5. added machine-readable Supplementary Table S5 and updated only the M09-affected rows in the existing cohort, role, and contrast tables; and
6. updated current-facing documentation while retaining superseded figures and historical result objects as an explicitly identified prior-release record;
7. corrected three pre-existing public code-hash mappings, registered two retained prior-release figure scripts, and made the existing hash validator insensitive to Git checkout line-ending style; and
8. verified that the public v2.0 figure entry point reproduces the Figure 1, Figure 3, and Figure 4 600-dpi PNG files and their legends with byte-identical SHA-256 values.

No expression model or statistical test was rerun during this repository synchronization. No manuscript file or accepted scientific result in the private project was modified. Pathway enrichment was not introduced.

Scientific comparison directions, cohort roles, thresholds, prespecified exclusions, random seeds, and interpretation boundaries were not changed. The mapping to original executed scripts and governing locks is in `MANUSCRIPT_CODE_MAP.csv`.
