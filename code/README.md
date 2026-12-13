# Programs

Run the [commands](../RUN_ORDER.md) from the repository root. The saved-data checks and plotting routines do not refit models. Complete reprocessing additionally requires original public data and the earlier program dependencies.

| Program | Function |
| --- | --- |
| [check_evidence.py](check_evidence.py) | Check file matches, study labels, design rank, saved effects, threshold membership and participant denominators |
| [rna.R](rna.R) | Estimate primary and joint-exclusion effects in GSE134431 |
| [compare.R](compare.R) | Match the two DFU-minus-DFS series by Entrez identifier and summarise signed estimates |
| [prepare_sources.py](prepare_sources.py) | Extract the 52 checksum-verified dependencies from a full local clone |
| [draw.py](../draw.py) | Render figures using [the figure-specific scripts](../figures/) |
