# Inspect raw-to-gene mappings and within-group dispersion. No new tests or estimates of significance.
args <- commandArgs(TRUE)
if(length(args)!=4L)stop("Supply repository directory, RPKM xlsx, corrected array matrix and new output directory.")
home <- normalizePath(args[1],winslash="/")
workbook <- normalizePath(args[2],winslash="/")
array_file <- normalizePath(args[3],winslash="/")
dest <- args[4]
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


write_out <- function(x,n)write.csv(x,file.path(dest,paste0(n,".csv")),row.names=FALSE,na="")
write_out(data.frame(stage=c("Input data rows","Blank symbols","Nonfinite values (rows)","Eligible rows","Rows with a unique Entrez mapping","Distinct genes"),n=c(nrow(raw_sheet)-3,sum(blank_symbol),sum(nonfinite_row),sum(valid_row),sum(unambiguous),nrow(gene_expression))),"RNA_mapping")
inspect <- function(m,ids,group,series,effects) {
  stopifnot(length(ids)==ncol(m),length(group)==ncol(m),all(c("DFU","DFS") %in% group),identical(colnames(m),as.character(ids)),!anyDuplicated(rownames(m)),!anyDuplicated(ids))
  ix <- match(rownames(m),as.character(effects$ENTREZID))
  stopifnot(length(ix)==nrow(effects),!anyNA(ix))
  av <- rowMeans(m)
  dif <- rowMeans(m[,group=="DFU"])-rowMeans(m[,group=="DFS"])
  stopifnot(max(abs(av-effects$AveExpr[ix]))<1e-7,max(abs(dif-effects$logFC[ix]))<1e-7)
  resid <- m
  for(g in unique(group))resid[,group==g] <- sweep(m[,group==g],1,rowMeans(m[,group==g]),"-")
  v <- rowSums(resid^2)/(ncol(m)-length(unique(group)))
  p <- t(apply(m,2,quantile,c(.1,.25,.5,.75,.9)))
  rownames(p) <- NULL
  sam <- data.frame(series=series,gsm=ids,group=group,q10=p[,1],q25=p[,2],median=p[,3],q75=p[,4],q90=p[,5],zeros=colSums(m==0))
  if(series=="GSE134431"){
    breaks <- c(-Inf,0,.1,.25,.5,1,2,4,6,Inf)
    labels <- c("0","(0,0.1]","(0.1,0.25]","(0.25,0.5]","(0.5,1]","(1,2]","(2,4]","(4,6]",">6")
  }else{
    breaks <- c(-Inf,4:11,Inf)
    labels <- c("<=4",paste0("(",4:10,",",5:11,"]"),">11")
  }
  k <- cut(av,breaks,labels=labels)
  b <- do.call(rbind,lapply(levels(k),function(i){
    r <- v[k==i]
    if(!length(r))return(NULL)
    data.frame(series=series,interval=i,genes=length(r),zero_variance=sum(r==0),q25=unname(quantile(r,.25)),median=median(r),q75=unname(quantile(r,.75)))
  }))
  print(b)
  list(samples=sam,variances=b)
}
rna <- inspect(gene_expression,sample_manifest$gsm_accession,sample_manifest$group_code,"GSE134431",read.csv(file.path(home,"data/rna_primary.csv.gz")))
a <- as.matrix(read.delim(array_file, row.names=1,check.names=FALSE))
f <- read.csv(file.path(home,"data/array_files.csv"),fileEncoding="UTF-8-BOM")
f <- f[f$series=="GSE80178",]
array <- inspect(a,f$gsm,f$group,"GSE80178",read.delim(file.path(home,"data/array_primary_DFS.tsv.gz")))
write_out(rbind(array$samples,rna$samples),"Sample_distributions")
write_out(rbind(array$variances,rna$variances),"Residual_variance")
writeLines(capture.output(sessionInfo()),file.path(dest,"sessionInfo.txt"))


