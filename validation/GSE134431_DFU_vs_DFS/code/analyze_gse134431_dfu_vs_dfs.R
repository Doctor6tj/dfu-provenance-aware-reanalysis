#!/usr/bin/env Rscript

# Public reproduction of the GSE134431 DFU-versus-DFS analysis and the
# prespecified comparison with the accepted GSE80178 DFU-versus-DFS effects.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop(
    "Usage: Rscript --vanilla analyze_gse134431_dfu_vs_dfs.R ",
    "<repository_root> <analysis_parameters.json> <new_output_directory>"
  )
}

repository_root <- normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
parameters_path <- normalizePath(args[[2L]], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(args[[3L]], winslash = "/", mustWork = FALSE)
if (dir.exists(output_dir)) stop("Output directory already exists: ", output_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

required_packages <- c(
  "readxl", "limma", "AnnotationDbi", "org.Hs.eg.db", "jsonlite", "digest"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]
if (length(missing_packages) > 0L) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
}

parameters <- jsonlite::read_json(parameters_path, simplifyVector = FALSE)
if (!identical(parameters$analysis_id, "GSE134431_DFU_DFS_VALIDATION")) {
  stop("Unexpected analysis_id in the parameter file")
}

resolve_repository_path <- function(relative_path, must_work = TRUE) {
  normalizePath(
    file.path(repository_root, relative_path),
    winslash = "/",
    mustWork = must_work
  )
}

sha256_file <- function(path) {
  tolower(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

write_csv <- function(x, path) {
  utils::write.csv(
    x, path, row.names = FALSE, na = "", quote = TRUE, fileEncoding = "UTF-8"
  )
}

write_csv_gz <- function(x, path) {
  connection <- gzfile(path, open = "wt", encoding = "UTF-8")
  on.exit(close(connection), add = TRUE)
  utils::write.csv(x, connection, row.names = FALSE, na = "", quote = TRUE)
}

first_nonempty <- function(x) {
  values <- unique(as.character(x[!is.na(x) & nzchar(trimws(as.character(x)))]))
  if (length(values) == 0L) NA_character_ else sort(values)[[1L]]
}

input_specs <- parameters$inputs
input_names <- names(input_specs)
input_identity <- do.call(rbind, lapply(input_names, function(input_name) {
  specification <- input_specs[[input_name]]
  path <- resolve_repository_path(specification$path)
  observed <- sha256_file(path)
  data.frame(
    input = input_name,
    repository_path = specification$path,
    expected_sha256 = tolower(specification$sha256),
    observed_sha256 = observed,
    identical = identical(observed, tolower(specification$sha256)),
    stringsAsFactors = FALSE
  )
}))
write_csv(input_identity, file.path(output_dir, "input_identity.csv"))
if (!all(input_identity$identical)) stop("One or more input identities differ")

source_workbook <- resolve_repository_path(input_specs$source_rpkm_workbook$path)
sample_manifest_path <- resolve_repository_path(input_specs$sample_manifest$path)
gse80178_effect_path <- resolve_repository_path(
  input_specs$gse80178_dfu_vs_dfs_reference$path
)

sample_manifest <- read.csv(
  sample_manifest_path, stringsAsFactors = FALSE, check.names = FALSE
)
logical_columns <- c("primary_include", "overlap31_sensitivity_exclude")
for (column in logical_columns) {
  sample_manifest[[column]] <- toupper(as.character(sample_manifest[[column]])) == "TRUE"
}

expected_manifest_columns <- c(
  "dataset_id", "gsm_accession", "workbook_sample_id", "external_id",
  "source_sample_alias", "group_code", "participant_alias", "primary_include",
  "overlap31_sensitivity_exclude"
)
if (!identical(names(sample_manifest), expected_manifest_columns)) {
  stop("Sample-manifest schema differs from the documented schema")
}
if (anyDuplicated(sample_manifest$gsm_accession) ||
    anyDuplicated(sample_manifest$workbook_sample_id)) {
  stop("Sample identifiers must be unique")
}
if (nrow(sample_manifest) != 21L) stop("The primary cohort must contain 21 samples")
primary_counts <- as.integer(
  table(factor(sample_manifest$group_code, levels = c("DFU", "DFS")))
)
if (!identical(primary_counts, c(13L, 8L))) {
  stop("The primary cohort must contain 13 DFU and 8 DFS samples")
}
excluded_gsm <- sort(
  sample_manifest$gsm_accession[sample_manifest$overlap31_sensitivity_exclude]
)
if (!identical(excluded_gsm, sort(c("GSM3946488", "GSM3946502")))) {
  stop("The overlap-31 sensitivity pair differs from the documented pair")
}

sample_sheet <- as.data.frame(
  readxl::read_excel(source_workbook, sheet = "Samples"),
  stringsAsFactors = FALSE
)
sample_sheet_index <- match(sample_manifest$workbook_sample_id, sample_sheet$`Sample ID`)
if (anyNA(sample_sheet_index)) stop("A documented sample is absent from the workbook")
sample_sheet_matched <- sample_sheet[sample_sheet_index, , drop = FALSE]
if (!identical(
  as.character(sample_sheet_matched$`External ID`), sample_manifest$external_id
)) stop("Workbook external identifiers differ from the sample manifest")
if (!identical(as.character(sample_sheet_matched$Group), sample_manifest$group_code)) {
  stop("Workbook group codes differ from the sample manifest")
}

raw_sheet <- readxl::read_excel(
  source_workbook, sheet = "181016_diabetic_rna-seq_results", col_names = FALSE
)
if (nrow(raw_sheet) < 4L || ncol(raw_sheet) != 25L) {
  stop("Unexpected RPKM worksheet dimensions")
}
header_sample_ids <- as.character(unlist(raw_sheet[3L, , drop = TRUE], use.names = FALSE))
sample_columns <- match(sample_manifest$workbook_sample_id, header_sample_ids)
if (anyNA(sample_columns) || anyDuplicated(sample_columns)) {
  stop("RPKM sample-column mapping is incomplete or not one-to-one")
}

source_gene_symbol <- trimws(as.character(raw_sheet[[1L]][4:nrow(raw_sheet)]))
rpkm <- do.call(cbind, lapply(sample_columns, function(column_index) {
  suppressWarnings(as.numeric(raw_sheet[[column_index]][4:nrow(raw_sheet)]))
}))
colnames(rpkm) <- sample_manifest$gsm_accession

blank_symbol <- is.na(source_gene_symbol) | !nzchar(source_gene_symbol)
nonfinite_row <- apply(rpkm, 1L, function(x) any(!is.finite(x)))
valid_row <- !blank_symbol & !nonfinite_row
if (any(rpkm[valid_row, , drop = FALSE] < 0)) {
  stop("The official RPKM matrix contains negative values")
}
source_gene_symbol <- source_gene_symbol[valid_row]
rpkm <- rpkm[valid_row, , drop = FALSE]
feature_id <- make.unique(source_gene_symbol, sep = "__DUPLICATE_ROW_")
rownames(rpkm) <- feature_id
log2_expression <- log2(rpkm + 1)
if (any(!is.finite(log2_expression))) stop("The transformed matrix is not finite")

annotation_db <- get("org.Hs.eg.db", envir = asNamespace("org.Hs.eg.db"))
valid_org_symbols <- AnnotationDbi::keys(annotation_db, keytype = "SYMBOL")
symbols_for_query <- sort(intersect(unique(source_gene_symbol), valid_org_symbols))
annotation_long <- AnnotationDbi::select(
  annotation_db,
  keys = symbols_for_query,
  columns = c("ENTREZID", "GENENAME"),
  keytype = "SYMBOL"
)
annotation_split <- split(annotation_long, annotation_long$SYMBOL)

symbol_annotation <- do.call(rbind, lapply(sort(unique(source_gene_symbol)), function(symbol) {
  rows <- annotation_split[[symbol]]
  entrez <- if (is.null(rows)) character(0) else sort(unique(as.character(
    rows$ENTREZID[!is.na(rows$ENTREZID) & nzchar(rows$ENTREZID)]
  )))
  chosen <- if (length(entrez) == 1L) entrez[[1L]] else NA_character_
  chosen_rows <- if (is.null(rows) || is.na(chosen)) rows else {
    rows[rows$ENTREZID == chosen, , drop = FALSE]
  }
  data.frame(
    source_gene_symbol = symbol,
    ENTREZID = chosen,
    GENENAME = if (is.null(chosen_rows)) NA_character_ else {
      first_nonempty(chosen_rows$GENENAME)
    },
    mapping_count = length(entrez),
    stringsAsFactors = FALSE
  )
}))
rownames(symbol_annotation) <- NULL
feature_mapping <- cbind(
  data.frame(
    feature_id = feature_id,
    source_gene_symbol = source_gene_symbol,
    stringsAsFactors = FALSE
  ),
  symbol_annotation[
    match(source_gene_symbol, symbol_annotation$source_gene_symbol),
    setdiff(names(symbol_annotation), "source_gene_symbol"),
    drop = FALSE
  ]
)

unambiguous <- feature_mapping$mapping_count == 1L & !is.na(feature_mapping$ENTREZID)
gene_to_features <- split(
  feature_mapping$feature_id[unambiguous], feature_mapping$ENTREZID[unambiguous]
)
gene_ids <- sort(names(gene_to_features))
gene_expression <- t(vapply(gene_ids, function(gene_id) {
  apply(
    log2_expression[gene_to_features[[gene_id]], , drop = FALSE],
    2L,
    stats::median
  )
}, numeric(ncol(log2_expression))))
rownames(gene_expression) <- gene_ids
colnames(gene_expression) <- colnames(log2_expression)

gene_annotation <- do.call(rbind, lapply(gene_ids, function(gene_id) {
  rows <- feature_mapping[unambiguous & feature_mapping$ENTREZID == gene_id, , drop = FALSE]
  data.frame(
    ENTREZID = gene_id,
    SYMBOL = first_nonempty(rows$source_gene_symbol),
    GENENAME = first_nonempty(rows$GENENAME),
    contributing_source_rows = nrow(rows),
    contributing_source_symbols = paste(
      sort(unique(rows$source_gene_symbol)), collapse = ";"
    ),
    stringsAsFactors = FALSE
  )
}))
rownames(gene_annotation) <- gene_annotation$ENTREZID

fit_profile <- function(expression_matrix, manifest, annotation) {
  group <- factor(manifest$group_code, levels = c("DFU", "DFS"))
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- c("DFU", "DFS")
  rownames(design) <- manifest$gsm_accession
  if (qr(design)$rank != 2L) stop("The design matrix is not full rank")
  contrast <- limma::makeContrasts(DFU_vs_DFS = DFU - DFS, levels = design)
  fit <- limma::lmFit(expression_matrix[, manifest$gsm_accession, drop = FALSE], design)
  fit <- limma::contrasts.fit(fit, contrast)
  fit <- limma::eBayes(
    fit, trend = FALSE, robust = TRUE, winsor.tail.p = c(0.05, 0.10)
  )
  result <- limma::topTable(
    fit, coef = "DFU_vs_DFS", number = Inf, adjust.method = "BH", sort.by = "none"
  )
  result <- data.frame(
    ENTREZID = rownames(result), result, check.names = FALSE, row.names = NULL
  )
  result$moderated_SE <- ifelse(
    is.finite(result$t) & result$t != 0, abs(result$logFC / result$t), NA_real_
  )
  result$BH_FDR_lt_0_05 <- result$adj.P.Val < 0.05
  annotation_index <- match(result$ENTREZID, rownames(annotation))
  cbind(
    result[, "ENTREZID", drop = FALSE],
    annotation[annotation_index, , drop = FALSE],
    result[, setdiff(names(result), "ENTREZID"), drop = FALSE]
  )
}

primary_manifest <- sample_manifest[sample_manifest$primary_include, , drop = FALSE]
sensitivity_manifest <- sample_manifest[
  sample_manifest$primary_include & !sample_manifest$overlap31_sensitivity_exclude,
  ,
  drop = FALSE
]
sensitivity_counts <- as.integer(
  table(factor(sensitivity_manifest$group_code, levels = c("DFU", "DFS")))
)
if (nrow(sensitivity_manifest) != 19L ||
    !identical(sensitivity_counts, c(12L, 7L))) {
  stop("The sensitivity cohort must contain 12 DFU and 7 DFS samples")
}

gene_annotation_for_results <- gene_annotation
gene_annotation_for_results$ENTREZID <- NULL
primary <- fit_profile(gene_expression, primary_manifest, gene_annotation_for_results)
sensitivity <- fit_profile(
  gene_expression, sensitivity_manifest, gene_annotation_for_results
)
if (!identical(primary$ENTREZID, sensitivity$ENTREZID)) {
  stop("Primary and sensitivity gene spaces differ")
}

write_csv_gz(primary, file.path(output_dir, "gse134431_gene_effects_primary.csv.gz"))
write_csv_gz(
  sensitivity,
  file.path(output_dir, "gse134431_gene_effects_overlap31_sensitivity.csv.gz")
)

sensitivity_index <- match(primary$ENTREZID, sensitivity$ENTREZID)
sensitivity_comparison <- data.frame(
  ENTREZID = primary$ENTREZID,
  SYMBOL = primary$SYMBOL,
  primary_logFC = primary$logFC,
  primary_P_Value = primary$P.Value,
  primary_adj_P_Val = primary$adj.P.Val,
  primary_BH_FDR_lt_0_05 = primary$BH_FDR_lt_0_05,
  sensitivity_logFC = sensitivity$logFC[sensitivity_index],
  sensitivity_P_Value = sensitivity$P.Value[sensitivity_index],
  sensitivity_adj_P_Val = sensitivity$adj.P.Val[sensitivity_index],
  sensitivity_BH_FDR_lt_0_05 = sensitivity$BH_FDR_lt_0_05[sensitivity_index],
  stringsAsFactors = FALSE
)
sensitivity_comparison$same_nonzero_direction <-
  sign(sensitivity_comparison$primary_logFC) ==
    sign(sensitivity_comparison$sensitivity_logFC) &
  sensitivity_comparison$primary_logFC != 0 &
  sensitivity_comparison$sensitivity_logFC != 0
sensitivity_comparison$significant_in_both_and_direction_stable <-
  sensitivity_comparison$primary_BH_FDR_lt_0_05 &
  sensitivity_comparison$sensitivity_BH_FDR_lt_0_05 &
  sensitivity_comparison$same_nonzero_direction

gse80178 <- utils::read.delim(
  gzfile(gse80178_effect_path), sep = "\t", stringsAsFactors = FALSE, check.names = FALSE
)
required_reference_columns <- c(
  "ENTREZID", "SYMBOL", "logFC", "P.Value", "adj.P.Val", "BH_FDR_lt_0_05"
)
if (!all(required_reference_columns %in% names(gse80178))) {
  stop("The GSE80178 reference table schema differs")
}
if (anyDuplicated(gse80178$ENTREZID) || anyDuplicated(primary$ENTREZID)) {
  stop("Entrez identifiers must be unique in both gene-effect tables")
}

gse134431_for_merge <- data.frame(
  ENTREZID = primary$ENTREZID,
  gse134431_symbol = primary$SYMBOL,
  gse134431_gene_name = primary$GENENAME,
  gse134431_primary_logFC = primary$logFC,
  gse134431_primary_moderated_SE = primary$moderated_SE,
  gse134431_primary_P_Value = primary$P.Value,
  gse134431_primary_adj_P_Val = primary$adj.P.Val,
  gse134431_primary_BH_FDR_lt_0_05 = primary$BH_FDR_lt_0_05,
  gse134431_sensitivity_logFC = sensitivity$logFC[sensitivity_index],
  gse134431_sensitivity_moderated_SE = sensitivity$moderated_SE[sensitivity_index],
  gse134431_sensitivity_P_Value = sensitivity$P.Value[sensitivity_index],
  gse134431_sensitivity_adj_P_Val = sensitivity$adj.P.Val[sensitivity_index],
  gse134431_sensitivity_BH_FDR_lt_0_05 =
    sensitivity$BH_FDR_lt_0_05[sensitivity_index],
  stringsAsFactors = FALSE
)
gse80178_for_merge <- data.frame(
  ENTREZID = as.character(gse80178$ENTREZID),
  gse80178_symbol = gse80178$SYMBOL,
  gse80178_logFC = gse80178$logFC,
  gse80178_moderated_SE = gse80178$moderated_SE,
  gse80178_P_Value = gse80178$P.Value,
  gse80178_adj_P_Val = gse80178$adj.P.Val,
  gse80178_BH_FDR_lt_0_05 = as.logical(gse80178$BH_FDR_lt_0_05),
  stringsAsFactors = FALSE
)
common <- merge(
  gse80178_for_merge,
  gse134431_for_merge,
  by = "ENTREZID",
  all = FALSE,
  sort = TRUE
)
common$same_nonzero_primary_direction <-
  sign(common$gse80178_logFC) == sign(common$gse134431_primary_logFC) &
  sign(common$gse80178_logFC) != 0 & sign(common$gse134431_primary_logFC) != 0
common$overlap31_sensitivity_direction_stable <-
  sign(common$gse134431_primary_logFC) ==
    sign(common$gse134431_sensitivity_logFC) &
  sign(common$gse134431_primary_logFC) != 0 &
  sign(common$gse134431_sensitivity_logFC) != 0
common$robust_cross_study_gene <-
  common$gse80178_BH_FDR_lt_0_05 &
  common$gse134431_primary_BH_FDR_lt_0_05 &
  common$same_nonzero_primary_direction &
  common$overlap31_sensitivity_direction_stable
common$evidence_tier <- ifelse(
  common$robust_cross_study_gene,
  "ROBUST_CROSS_STUDY_COMPATIBLE",
  ifelse(
    common$gse80178_BH_FDR_lt_0_05 &
      !common$gse134431_primary_BH_FDR_lt_0_05,
    "GSE80178_PRIMARY_ONLY_NOT_REPLICATED",
    ifelse(
      !common$gse80178_BH_FDR_lt_0_05 &
        common$gse134431_primary_BH_FDR_lt_0_05,
      "GSE134431_PRIMARY_ONLY_NOT_REPLICATED",
      ifelse(
        common$same_nonzero_primary_direction,
        "DIRECTION_CONCORDANT_NO_BOTH_FDR",
        "DIRECTION_DISCORDANT_NO_BOTH_FDR"
      )
    )
  )
)
write_csv_gz(common, file.path(output_dir, "cross_study_gene_comparison.csv.gz"))

finite_common <- is.finite(common$gse80178_logFC) &
  is.finite(common$gse134431_primary_logFC)
nonzero_common <- finite_common & common$gse80178_logFC != 0 &
  common$gse134431_primary_logFC != 0
cross_summary <- data.frame(
  metric = c(
    "common_entrez_genes", "finite_effect_pairs", "nonzero_effect_pairs",
    "same_nonzero_sign_pairs", "same_nonzero_sign_fraction", "pearson_logFC",
    "spearman_logFC", "gse80178_primary_BH_FDR_lt_0_05",
    "gse134431_primary_BH_FDR_lt_0_05",
    "gse134431_sensitivity_BH_FDR_lt_0_05", "robust_cross_study_genes"
  ),
  value = c(
    nrow(common),
    sum(finite_common),
    sum(nonzero_common),
    sum(common$same_nonzero_primary_direction[nonzero_common], na.rm = TRUE),
    mean(common$same_nonzero_primary_direction[nonzero_common], na.rm = TRUE),
    stats::cor(
      common$gse80178_logFC[finite_common],
      common$gse134431_primary_logFC[finite_common],
      method = "pearson"
    ),
    stats::cor(
      common$gse80178_logFC[finite_common],
      common$gse134431_primary_logFC[finite_common],
      method = "spearman"
    ),
    sum(common$gse80178_BH_FDR_lt_0_05, na.rm = TRUE),
    sum(common$gse134431_primary_BH_FDR_lt_0_05, na.rm = TRUE),
    sum(common$gse134431_sensitivity_BH_FDR_lt_0_05, na.rm = TRUE),
    sum(common$robust_cross_study_gene, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)
write_csv(cross_summary, file.path(output_dir, "cross_study_direction_summary.csv"))

primary_fdr_count <- sum(primary$BH_FDR_lt_0_05, na.rm = TRUE)
sensitivity_fdr_count <- sum(sensitivity$BH_FDR_lt_0_05, na.rm = TRUE)
robust_gene_count <- sum(common$robust_cross_study_gene, na.rm = TRUE)
expected <- parameters$expected_results
observed_key_results <- c(
  primary_fdr_count,
  sensitivity_fdr_count,
  nrow(common),
  robust_gene_count
)
expected_key_results <- as.numeric(c(
  expected$primary_gene_BH_FDR_lt_0_05,
  expected$sensitivity_gene_BH_FDR_lt_0_05,
  expected$common_entrez_genes,
  expected$robust_cross_study_genes
))
if (!all(observed_key_results == expected_key_results)) {
  stop("Key result counts differ from the documented accepted values")
}

analysis_summary <- list(
  schema_version = "1.0",
  analysis = "GSE134431 independent DFU-versus-DFS validation",
  cohort = list(
    primary = list(n = 21L, DFU = 13L, DFS = 8L),
    overlap31_sensitivity = list(
      n = 19L, DFU = 12L, DFS = 7L, excluded_gsm = excluded_gsm
    )
  ),
  differential_expression = list(
    primary_gene_BH_FDR_lt_0_05 = primary_fdr_count,
    sensitivity_gene_BH_FDR_lt_0_05 = sensitivity_fdr_count,
    fdr_threshold = 0.05,
    fold_change_threshold = NULL
  ),
  cross_study = list(
    common_entrez_genes = nrow(common),
    robust_gene_count = robust_gene_count,
    raw_expression_pooling = FALSE,
    meta_analysis = FALSE,
    dfu_vs_nfs_used = FALSE
  ),
  pathway = list(
    robustness = "not estimable without a prospectively specified pathway collection",
    enrichment_performed = FALSE
  )
)
jsonlite::write_json(
  analysis_summary,
  file.path(output_dir, "analysis_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  null = "null",
  digits = 16
)
writeLines(
  capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"), useBytes = TRUE
)

message("GSE134431 validation reproduction completed in: ", output_dir)
