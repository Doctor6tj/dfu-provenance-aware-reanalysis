# Current submission figures

The current Scientific Reports v2.0 submission-facing files are:

- `Figure_1_Study_Design_v2.0.pdf`, the matching 600-dpi PNG and SVG, and `Figure_1_legend_v2.0.txt`.
- `Figure2.pdf` and `Figure2_legend.txt` (unchanged).
- `Figure_3_Provenance_and_Sensitivity_v2.0.pdf`, the matching 600-dpi PNG, and `Figure_3_legend_v2.0.txt`.
- `Figure_4_Cross_Study_Robustness_v2.0.pdf`, the matching 600-dpi PNG, and `Figure_4_legend_v2.0.txt`.
- `FigureS1.pdf` and `FigureS1_legend.txt` (unchanged).

Earlier `v02`, `G15`, and unversioned Figure 1/Figure 3/Figure 4 files are retained only to preserve the public history of the prior release. They are superseded by the v2.0 files and must not be used as current manuscript figures.

Rebuild the current figures with `04_code/Python/build_scientific_reports_v2_figures.py`. Figure 1 uses `04_code/configs/Figure1_layout_spec_scientific_reports_v2.json` as the single source for its SVG, PDF, and 600-dpi PNG geometry. Figure 3 reads the accepted public M04 reuse and comparator-classification objects. Figure 4 reads the accepted public M09 result objects. The renderers do not repeat expression modeling or pathway analysis.
