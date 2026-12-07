# Figures after the GSE80178 platform correction

The corrected figures are `Figure1_Platform2_Correction.pdf`, `Figure3_Platform2_Correction.pdf`, and `Figure4_Platform2_Correction.pdf`, with their corresponding PNG and legend files. The corrected supplementary figure is `FigureS1_Categories_Correction.pdf`. Figure 2 is unchanged. Each correction has a saved R or Python generator in `04_code`. The prior v2.0 files below preserve the earlier release and contain superseded GSE80178-derived results.

The earlier Scientific Reports v2.0 files were:

- `Figure_1_Study_Design_v2.0.pdf`, the matching 600-dpi PNG and SVG, and `Figure_1_legend_v2.0.txt`.
- `Figure2.pdf` and `Figure2_legend.txt` (unchanged).
- `Figure_3_Provenance_and_Sensitivity_v2.0.pdf`, the matching 600-dpi PNG, and `Figure_3_legend_v2.0.txt`.
- `Figure_4_Cross_Study_Robustness_v2.0.pdf`, the matching 600-dpi PNG, and `Figure_4_legend_v2.0.txt`.
- `FigureS1.pdf` and `FigureS1_legend.txt` (historical labels; use the corrected S1 files above).

Earlier `v02`, `G15`, unversioned, and v2.0 Figure 1/Figure 3/Figure 4 files are retained to preserve the public history of the prior release.

For corrected figures, run `04_code/Python/plot_platform2_corrected_figure1.py`, `04_code/Python/plot_platform2_corrected_figures.py`, and `04_code/R/export_figureS1_corrected_categories_v1.R` as described in `RUN_ORDER.md`. The renderers read saved source tables and do not repeat expression modelling or pathway analysis.
