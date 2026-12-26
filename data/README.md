# Data accompanying the figures

The compressed tables contain derived expression estimates, gene tests or embedding coordinates. Raw patient files are not distributed. The [source guide](../DATA_ACCESS.md) lists the public series. The [study description](../validation/GSE134431_DFU_vs_DFS/) identifies the specific RNA estimates.

- Array file names, public labels and scan dates are in [array_files.csv](array_files.csv). Cross-study number matches are in [label_matches.csv](label_matches.csv).
- The array estimates cover primary and one-array exclusion comparisons with DFS, NFS and their equally weighted mean. The two RNA tables refer to the primary and joint-exclusion comparisons. The signed comparison is summarised in [cross_summary.csv](cross_summary.csv).
- [cell_tests.csv.gz](cell_tests.csv.gz) contains the 65,624 participant-level tests. The [UMAP coordinates](umap.csv.gz), five category and plotting tables, and [model eligibility](../supplementary_tables/Table_S2_Model_eligibility.csv) accompany Figure S1.
- Supplementary Table S2 uses shorter participant labels. The numeric suffixes refer to the same public aliases as the plotting tables within GSE165816.

- [Array exclusion comparison](array_exclusion_comparison.csv.gz) includes the mean RNA value and the 11-array effects. The two [intact-skin primary](array_primary_DFS_vs_NFS.tsv.gz) and [exclusion](array_sensitivity_DFS_vs_NFS.tsv.gz) results concern the DFS minus NFS comparison only.

The array_omissions.csv.gz table contains 26,015 genes per omission for the DFU-minus-DFS comparison. GSE68183_gene.csv.gz and GSE80178_gene.csv.gz give the two control-only fits separately. In those files identifier is the Entrez identifier. Columns in sensitivity_membership.csv.gz flag RNA eligibility and agreement for each setting. Ineligible genes have false agreement flags for the filtered fits. For rna_filter.csv.gz, mean21 uses log2(RPKM + 1) over all 21 samples. The rna_filtered and rna_trend files contain full RNA test results for the additional models.

The file [foot_files.csv](foot_files.csv) lists compressed sizes and SHA-256 digests of the 14 foot libraries. The RNA expression workbook is identified in [Table S3](../supplementary_tables/Table_S3_RNA_input.csv).
