# Programs

Run the [commands](../RUN_ORDER.md) from the repository root. The saved-data checks and plotting routines do not refit models. Complete reprocessing additionally requires original public data and the earlier program dependencies.

| Program | Function |
| --- | --- |
| [check_evidence.py](check_evidence.py) | Check file matches, study labels, design rank, saved effects, threshold membership and participant denominators |
| [rna.R](rna.R) | Estimate primary and joint-exclusion effects in GSE134431 |
| [compare.R](compare.R) | Match the two DFU-minus-DFS series by Entrez identifier and summarise signed estimates |
| [prepare_sources.py](prepare_sources.py) | Extract the 52 checksum-verified dependencies from a full local clone |
| [draw.py](../draw.py) | Render figures using [the figure-specific scripts](../figures/) |
| [diagnostics.R](diagnostics.R) | Reconstruct per-sample expression quantiles, mapping counts and unmoderated gene variance summaries |
| [plot_diagnostics.py](plot_diagnostics.py) | Render Supplementary Figure S2 |
| [compare_checks.py](compare_checks.py) | Reconstruct the retrospective array exclusion and RNA abundance comparisons from saved estimates |

## Additional analysis programs

- arrays.R starts from the two CEL archives and performs the 12 omission fits and separate control-only fits.
- rna_sensitivity.R fits the filtered RNA models with and without a trend on a common gene set.
- summarise.py applies the original sign rule after per-fit BH adjustment.
- plot_sensitivity.py produces Figure S3. See RUN_ORDER.md for commands.

The optional raw-data checks in check_evidence.py verify scan fields, file digests and the rank of each reduced design. The rna_checks.py script verifies the expression workbook, mapped group differences and descriptive summaries in Table S5. See [the instructions](../RUN_ORDER.md) for the required file locations.
