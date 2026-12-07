# Machine-readable supplementary tables

The corrected cross-study table is `Supplementary_Table_S5_Platform2_Correction.csv.gz`, containing 22,318 shared Entrez genes. The older v2.0 S5 file remains as a historical record and reflects the superseded 1.0 ST configuration. The `direction_category` field in the corrected table separates zero effects from opposite signs.

The earlier Scientific Reports v2.0 supplementary data files were:

- `Supplementary_Table_S1_Exact_Sample_Reuse_v01.csv`: exact GSE68183/GSE80178 source-object reuse pairs.
- `Supplementary_Table_S2_Participant_Sample_Interface_v01.csv`: participant/specimen interface, including the 21 GSE134431 validation samples.
- `Supplementary_Table_S3_Dataset_Roles_and_Comparability_v01.csv`: dataset roles, transformations, and quantitative boundaries.
- `Supplementary_Table_S4_Comparator_Compatibility_v01.csv`: declared contrasts and comparator compatibility.
- `Supplementary_Table_S5_GSE134431_Cross_Study_Robustness_v2.0.csv.gz`: 17,986 common Entrez genes under the superseded 1.0 ST configuration; do not use for current results.

The existing Table 1 machine-readable source files remain alongside the supplementary tables. Historical S1-S4 filenames are retained for continuity; only M09-affected rows were updated. S5 contains no pathway-enrichment results because pathway robustness was not estimated.
