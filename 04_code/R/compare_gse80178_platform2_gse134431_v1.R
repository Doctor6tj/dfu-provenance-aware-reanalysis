#!/usr/bin/env Rscript

# Compare saved effects under the previously specified cross-study rule.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript compare_gse80178_platform2_gse134431_v1.R <80178.tsv.gz> <134431_primary.csv.gz> <134431_sensitivity.csv.gz> <new_output_dir>")
}
if (file.exists(args[[4L]])) stop("Output already exists")
paths <- normalizePath(args[1:3], winslash = "/", mustWork = TRUE)
output_dir <- args[[4L]]

read_table <- function(path, separator) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  read.table(con, header = TRUE, sep = separator, quote = if (separator == ",") "\"" else "",
             check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(ENTREZID = "character"))
}
array <- read_table(paths[[1L]], "\t")
primary <- read_table(paths[[2L]], ",")
sensitivity <- read_table(paths[[3L]], ",")
required <- c("ENTREZID", "SYMBOL", "logFC", "moderated_SE", "P.Value", "adj.P.Val", "BH_FDR_lt_0_05")
for (table in list(array, primary, sensitivity)) {
  if (!all(required %in% names(table)) || anyDuplicated(table$ENTREZID)) stop("Input schema or identifier violation")
  if (any(!is.finite(table$logFC)) || any(!is.finite(table$adj.P.Val))) stop("Nonfinite input effects or adjusted P values")
  if (!all(table$BH_FDR_lt_0_05 == (table$adj.P.Val < 0.05))) stop("Stored significance flag mismatch")
}
if (!setequal(primary$ENTREZID, sensitivity$ENTREZID)) stop("GSE134431 primary/sensitivity gene sets differ")
sensitivity <- sensitivity[match(primary$ENTREZID, sensitivity$ENTREZID), ]
first <- data.frame(
  ENTREZID = array$ENTREZID, gse80178_symbol = array$SYMBOL,
  gse80178_logFC = array$logFC, gse80178_moderated_SE = array$moderated_SE,
  gse80178_P_Value = array$P.Value, gse80178_adj_P_Val = array$adj.P.Val,
  gse80178_BH_FDR_lt_0_05 = array$BH_FDR_lt_0_05
)
second <- data.frame(
  ENTREZID = primary$ENTREZID, gse134431_symbol = primary$SYMBOL,
  gse134431_gene_name = primary$GENENAME, gse134431_primary_logFC = primary$logFC,
  gse134431_primary_moderated_SE = primary$moderated_SE, gse134431_primary_P_Value = primary$P.Value,
  gse134431_primary_adj_P_Val = primary$adj.P.Val,
  gse134431_primary_BH_FDR_lt_0_05 = primary$BH_FDR_lt_0_05,
  gse134431_sensitivity_logFC = sensitivity$logFC,
  gse134431_sensitivity_moderated_SE = sensitivity$moderated_SE,
  gse134431_sensitivity_P_Value = sensitivity$P.Value,
  gse134431_sensitivity_adj_P_Val = sensitivity$adj.P.Val,
  gse134431_sensitivity_BH_FDR_lt_0_05 = sensitivity$BH_FDR_lt_0_05
)
common <- merge(first, second, by = "ENTREZID", all = FALSE, sort = TRUE)
if (!nrow(common)) stop("No common Entrez IDs")
common$same_nonzero_primary_direction <- sign(common$gse80178_logFC) == sign(common$gse134431_primary_logFC) &
  common$gse80178_logFC != 0 & common$gse134431_primary_logFC != 0
common$overlap31_sensitivity_direction_stable <- sign(common$gse134431_primary_logFC) ==
  sign(common$gse134431_sensitivity_logFC) & common$gse134431_primary_logFC != 0 &
  common$gse134431_sensitivity_logFC != 0
common$robust_cross_study_gene <- common$gse80178_BH_FDR_lt_0_05 &
  common$gse134431_primary_BH_FDR_lt_0_05 & common$same_nonzero_primary_direction &
  common$overlap31_sensitivity_direction_stable
common$direction_category <- ifelse(common$gse80178_logFC == 0 | common$gse134431_primary_logFC == 0,
  "ZERO_EFFECT", ifelse(common$same_nonzero_primary_direction, "SAME_DIRECTION", "OPPOSITE_DIRECTION"))

nonzero <- common$gse80178_logFC != 0 & common$gse134431_primary_logFC != 0
summary <- data.frame(
  metric = c("common_entrez_genes", "nonzero_effect_pairs", "same_nonzero_sign_pairs",
    "same_nonzero_sign_fraction", "pearson_logFC", "spearman_logFC",
    "gse80178_primary_BH_FDR_lt_0_05", "gse134431_primary_BH_FDR_lt_0_05",
    "robust_cross_study_genes"),
  value = c(nrow(common), sum(nonzero), sum(common$same_nonzero_primary_direction),
    mean(common$same_nonzero_primary_direction[nonzero]),
    cor(common$gse80178_logFC, common$gse134431_primary_logFC, method = "pearson"),
    cor(common$gse80178_logFC, common$gse134431_primary_logFC, method = "spearman"),
    sum(common$gse80178_BH_FDR_lt_0_05), sum(common$gse134431_primary_BH_FDR_lt_0_05),
    sum(common$robust_cross_study_gene))
)
dir.create(output_dir, recursive = TRUE)
con <- gzfile(file.path(output_dir, "cross_study_gene_comparison.csv.gz"), "wt")
write.csv(common, con, row.names = FALSE, na = "")
close(con)
write.csv(summary, file.path(output_dir, "cross_study_direction_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
print(summary)
