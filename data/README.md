# Data accompanying the figures

The compressed tables contain derived expression estimates, gene tests or embedding coordinates. Raw patient files are not distributed. The [source guide](../DATA_ACCESS.md) lists the public series. The [study description](../validation/GSE134431_DFU_vs_DFS/) identifies the specific RNA estimates.

- Array file names, public labels and scan dates are in [array_files.csv](array_files.csv). Cross-study number matches are in [label_matches.csv](label_matches.csv).
- The array estimates cover primary and one-array exclusion comparisons with DFS, NFS and their equally weighted mean. The two RNA tables refer to the primary and joint-exclusion comparisons. The signed comparison is summarised in [cross_summary.csv](cross_summary.csv).
- [cell_tests.csv.gz](cell_tests.csv.gz) contains the 65,624 participant-level tests. The [UMAP coordinates](umap.csv.gz), five category and plotting tables, and [model eligibility](../supplementary_tables/Table_S2_Model_eligibility.csv) accompany Figure S1.
- Supplementary Table S2 uses shorter participant labels. The numeric suffixes refer to the same public aliases as the plotting tables within GSE165816.
