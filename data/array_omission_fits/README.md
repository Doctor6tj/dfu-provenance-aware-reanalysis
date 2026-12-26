# Supplementary Data. Gene-level results for each single-array omission

The 12 files correspond to the 12 rows of Supplementary Table S4, sheet “Array omissions”. The accession in a filename identifies the array left out of GSE80178. Each CSV contains 104,060 rows, with one block of 26,015 Entrez identifiers per contrast. The data were exported from the previously fitted omission models. The index gives the SHA-256 digest of each uncompressed CSV.

| contrast | Difference on the log2 expression scale |
| --- | --- |
| DFS | DFU minus DFS |
| NFS | DFU minus NFS |
| pooled | DFU minus the equally weighted mean of DFS and NFS |
| DFS_vs_NFS | DFS minus NFS |

DFU denotes diabetic foot ulcer, DFS denotes intact diabetic foot skin and NFS denotes intact nondiabetic foot skin. ENTREZID is the gene identifier. logFC is the estimated difference and t is the moderated t statistic. P.Value is the two-sided raw P value. adj.P.Val is the Benjamini–Hochberg adjusted P value for one contrast in one omission, before matching to RNA. No adjustment was made across omissions. The fits share arrays.

For the counts in Table S4, use adj.P.Val < 0.05. A pooled-only gene meets this threshold for pooled and misses it for both DFS and NFS in the same omission. Only the DFS contrast enters the cross-platform comparison. The smaller DFS extract in Supplementary Code supports plotting and consistency checks. Neither copy represents additional measurements.

The accompanying Supplementary Code includes code/arrays.R for reproducing the estimates from the original CEL files and code/check_omissions.py for checking these files without fitting any models.
