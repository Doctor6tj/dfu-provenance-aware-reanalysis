# Code provenance

`code/analyze_gse134431_dfu_vs_dfs.R` is a public-facing adaptation of the
script used for the accepted GSE134431 computation. The private source script
has SHA-256:

```text
7f62ce2288cd216002a5a63db7688a11bd72de8be79325355b860b03f62adae7
```

The public adaptation removes project-management interfaces, machine-specific
locations, diagnostic-only objects, and private archive terminology. It keeps
the scientific operations unchanged: sample membership, paired overlap-31
sensitivity, `log2(RPKM + 1)`, symbol-to-Entrez mapping, median aggregation,
limma design and contrast, empirical-Bayes options, BH correction, common-gene
intersection, direction requirements, and the two-study robustness rule.

The public script writes descriptive filenames and verifies the key expected
counts against `config/analysis_parameters.json`. It does not read or use the
GSE80178 DFU-versus-NFS contrast and it contains no pathway-enrichment step.
