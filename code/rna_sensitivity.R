# Post hoc RNA sensitivity. See SENSITIVITY_PLAN.md.
args <- commandArgs(TRUE)
if(length(args)!=3L)stop("Supply repository directory, RPKM xlsx, and new output directory.")
home <- normalizePath(args[1],winslash="/")
workbook <- normalizePath(args[2],winslash="/")

dest <- args[3]
if(dir.exists(dest))stop("Choose a new directory")
dir.create(dest,recursive=TRUE)
parameters <- jsonlite::read_json(file.path(home,"data/analysis_parameters.json"))
stopifnot(digest::digest(file=workbook, algo="sha256",serialize=FALSE)==parameters$inputs$source_rpkm_workbook$sha256)
source_workbook <- workbook
sample_manifest <- read.csv(file.path(home,"data/rna_samples.csv"),check.names=FALSE)
first_nonempty <- function(x) {
  values <- unique(as.character(x[!is.na(x) & nzchar(trimws(as.character(x)))]))
  if (length(values) == 0L) NA_character_ else sort(values)[[1L]]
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


stopifnot(nrow(gene_expression)==26107L,ncol(gene_expression)==21L,
  all(lengths(gene_to_features)==1L),packageVersion("limma")=="3.66.0",
  packageVersion("org.Hs.eg.db")=="3.22.0",!anyDuplicated(sample_manifest$gsm_accession))
stopifnot(digest::digest(file=file.path(home,"data/rna_samples.csv"),algo="sha256",serialize=FALSE)==parameters$inputs$sample_manifest$sha256)
eligible <- rowSums(gene_expression >= 1) >= 3L # log2(RPKM+1) >= 1 iff RPKM >= 1
excluded <- c("GSM3946488","GSM3946502")
stopifnot(setequal(sample_manifest$gsm_accession[as.logical(sample_manifest$overlap31_sensitivity_exclude)],excluded))
save_csv <- function(df,name){
 con <- gzfile(file.path(dest,paste0(name,".csv.gz")),"wt");on.exit(close(con))
 write.csv(df,con,row.names=FALSE,na="")
}
save_csv(data.frame(ENTREZID=gene_ids,eligible=eligible,mean21=rowMeans(gene_expression),
     samples_RPKM_ge_1=rowSums(gene_expression>=1)),"rna_filter")
for (cohort in c("primary","overlap31_sensitivity")){
 m <- if(cohort=="primary")sample_manifest else subset(sample_manifest,!gsm_accession %in% excluded)
 group <- factor(m$group_code,levels=c("DFU","DFS"))
 design <- model.matrix(~0+group);colnames(design)<-levels(group)
 stopifnot(all(table(group)==if(cohort=="primary")c(13,8) else c(12,7)))
 for (model in c("filtered","trend")){
  mat <- gene_expression[eligible,m$gsm_accession,drop=FALSE]
  fit <- limma::lmFit(mat,design)
  fit <- limma::contrasts.fit(fit,limma::makeContrasts(DFU-DFS,levels=design))
  fit <- limma::eBayes(fit,trend=(model=="trend"),robust=TRUE,winsor.tail.p=c(.05,.10))
  a <- limma::topTable(fit,coef=1,number=Inf,adjust.method="BH",sort.by="none")
  orig <- read.csv(file.path(home,"data",paste0("rna_",cohort,".csv.gz")))
  ix <- match(rownames(a),as.character(orig$ENTREZID))
  stopifnot(!anyNA(ix),max(abs(a$logFC-orig$logFC[ix]))<1e-7,
      max(abs(a$adj.P.Val-p.adjust(a$P.Value,"BH")))<1e-10)
  a$moderated_SE <- as.numeric(fit$stdev.unscaled[,1]*sqrt(fit$s2.post))
  name <- paste("rna",model,cohort,sep="_")
  save_csv(data.frame(ENTREZID=rownames(a),a,row.names=NULL),name)
  message(name," genes=",nrow(a)," significant=",sum(a$adj.P.Val<.05))
 }
}
writeLines(capture.output(sessionInfo()),file.path(dest,"rna_session.txt"))


