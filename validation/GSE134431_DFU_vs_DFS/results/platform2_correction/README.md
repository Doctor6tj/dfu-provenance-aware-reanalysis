# GSE80178 platform correction

The GSE80178 and GSE68183 CEL files identify the Affymetrix Human Gene 2.0 ST platform. A previous analysis used the 1.0 ST platform design and annotation. The corrected GSE80178 analysis uses `pd.hugene.2.0.st` 3.14.1 and `hugene20sttranscriptcluster.db` 8.8.0. Older results and figures are retained as historical records.

The corrected all-12 GSE80178 analysis contains 6 DFU, 3 DFS and 3 NFS arrays. It uses RMA core summarisation, unambiguous Entrez annotation, median aggregation within gene, and the existing limma model with contrast-specific BH correction. The separately specified sensitivity analysis omits GSM2114233. Under the corrected platform, GSM2114232 has the widest relative log-expression distribution and lowest mean pairwise correlation; this observation does not change the specified primary sample set.

The GSE134431 primary and overlap-31 sensitivity effect tables are unchanged. Comparing them with the corrected GSE80178 DFU-versus-DFS effects gives 22,318 common genes and 1,496 genes meeting the existing two-study rule. The rule requires both primary BH FDR values below 0.05, the same nonzero direction and direction stability after joint exclusion of GSM3946488 and GSM3946502. The DFU-versus-NFS contrast is separate. Pathway robustness remains unestimated because no collection was specified prospectively.

The complete cross-study comparison and summary are in this directory. The `direction_category` field distinguishes same-sign, opposite-sign and zero-effect pairs. The `reuse` folder contains the corrected six-pair control comparison and comparator classifications. Corrected GSE80178 effect tables and their generating parameters are under `05_analysis_steps/M03_PLATFORM2_CORRECTION/runs` and `04_code/parameter_manifests`.

All-12 and n=11 GSE80178 analyses were each repeated in the same recorded software environment. Their feature and gene result tables matched the corresponding repeat at the decompressed-byte level. An independent calculation verified the BH adjustment and the cross-study rule. The underlying source files are public through GEO and are not redistributed here.
