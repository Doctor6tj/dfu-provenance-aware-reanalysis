# Usage: Rscript --vanilla code/arrays.R ROOT RAW_DIRECTORY NEW_DIRECTORY
# RAW_DIRECTORY contains GSE80178/GSE80178_RAW.tar and GSE68183/GSE68183_RAW.tar
args <- commandArgs(TRUE)
stopifnot(length(args)==3, !dir.exists(args[3]))
home <- normalizePath(args[1]); raw <- normalizePath(args[2]); out <- args[3]
dir.create(out, recursive=TRUE)
suppressPackageStartupMessages({
 library(oligo); library(limma); library(hugene20sttranscriptcluster.db)
})
stopifnot(packageVersion("pd.hugene.2.0.st")=="3.14.1",packageVersion("hugene20sttranscriptcluster.db")=="8.8.0",packageVersion("limma")=="3.66.0")
v <- read.csv(file.path(home,"data","array_files.csv"),stringsAsFactors=FALSE)
stopifnot(nrow(v)==18,!anyDuplicated(v$gsm))
scratch <- tempfile("raw_arrays_");dir.create(scratch)
for(s in unique(v$series)){
  x <- v[v$series==s,]
  stopifnot(all(grepl("^GSM[0-9]+_[[:alnum:]_]+\\.CEL\\.gz$",x$archive_member)))
  utils::untar(file.path(raw,s,paste0(s,"_RAW.tar")),files=x$archive_member,exdir=scratch,tar="internal")
}
v$path <- file.path(scratch,sub("\\.gz$","",v$archive_member))
for(i in seq_len(nrow(v))){
  input <- gzfile(file.path(scratch,v$archive_member[i]),"rb")
  buf <- readBin(input,what="raw",n=v$bytes_uncompressed[i]+1L)
  close(input)
  stopifnot(length(buf)==v$bytes_uncompressed[i],digest::digest(buf,algo="sha256",serialize=FALSE)==v$sha256[i])
  writeBin(buf,v$path[i])
}
save_table <- function(x,name){
 con <- gzfile(file.path(out,paste0(name,".csv.gz")),"wt")
 on.exit(close(con))
 write.csv(x,con,row.names=FALSE,na="")
}
map_probes <- function(ids){
  x <- AnnotationDbi::select(hugene20sttranscriptcluster.db,keys=ids,keytype="PROBEID",columns=c("SYMBOL","ENTREZID","GENENAME"))
  x <- unique(x[!is.na(x$ENTREZID) & nzchar(x$ENTREZID),c("PROBEID","ENTREZID")])
  x <- x[!duplicated(x$PROBEID)&!duplicated(x$PROBEID,fromLast=TRUE),]
  idx <- split(match(x$PROBEID,ids),as.character(x$ENTREZID))
  stopifnot(length(ids)==53617,nrow(x)==28690,length(idx)==26015,!anyNA(unlist(idx)))
  idx
}
collapse <- function(mat,idx){
  gene <- mat[vapply(idx,function(x)x[1],1L),,drop=FALSE]
  rownames(gene)<-names(idx)
  for(id in names(idx)[lengths(idx)>1])gene[id,] <- apply(mat[idx[[id]],,drop=FALSE],2,median)
  gene
}
fit_matrix <- function(m,x,control=FALSE){
  group <- factor(x$group,levels=if(control)c("DFS","NFS") else c("DFU","DFS","NFS"))
  des <- model.matrix(~0+group);colnames(des)<-levels(group)
  stopifnot(qr(des)$rank==ncol(des),identical(colnames(m),x$gsm))
  ct <- if(control)makeContrasts(DFS_vs_NFS=DFS-NFS,levels=des) else makeContrasts(
    DFS=DFU-DFS,NFS=DFU-NFS,pooled=DFU-(DFS+NFS)/2,DFS_vs_NFS=DFS-NFS,levels=des)
  fit <- eBayes(contrasts.fit(lmFit(m,des),ct),trend=FALSE,robust=TRUE,winsor.tail.p=c(.05,.10))
  ans <- lapply(colnames(ct),function(z){
   a <- topTable(fit,coef=z,number=Inf,sort.by="none",adjust.method="BH")
   stopifnot(max(abs(p.adjust(a$P.Value,"BH")-a$adj.P.Val))<1e-10)
   data.frame(ENTREZID=rownames(a),a[,c("logFC","t","P.Value","adj.P.Val")],row.names=NULL)
  })
  names(ans) <- colnames(ct)
  ans
}
process <- function(x){
  rawset <- oligo::read.celfiles(x$path,pkgname="pd.hugene.2.0.st",verbose=FALSE)
  Biobase::sampleNames(rawset)<-x$gsm
  m <- Biobase::exprs(oligo::rma(rawset,background=TRUE,normalize=TRUE,target="core"))
  colnames(m)<-x$gsm
  m
}
full <- v[v$series=="GSE80178",]
stopifnot(nrow(full)==12,all(table(full$group)[c("DFU","DFS","NFS")]==c(6,3,3)))
totals <- list()
for(omit in c("GSM2114233","GSM2114232",setdiff(full$gsm,c("GSM2114233","GSM2114232")))){
 message(Sys.time(),"  Omit ",omit)
 x <- full[full$gsm!=omit,]
 m <- process(x)
 if(!length(totals)){ids <- rownames(m); idx <- map_probes(ids)}
 stopifnot(identical(ids,rownames(m)))
 a <- fit_matrix(collapse(m,idx),x)
 n <- vapply(a,function(b)sum(b$adj.P.Val<.05),numeric(1))
 only <- sum(a$pooled$adj.P.Val<.05 & a$DFS$adj.P.Val>=.05 & a$NFS$adj.P.Val>=.05)
 if(omit=="GSM2114233")for(k in names(a)){
  orig <- read.delim(file.path(home,"data",paste0("array_sensitivity_",k,".tsv.gz")))
  b <- a[[k]]
  z <- match(b$ENTREZID,orig$ENTREZID)
  err <- sapply(c("logFC","t","P.Value","adj.P.Val"),function(nm)max(abs(b[[nm]]-orig[[nm]][z])))
  print(err);stopifnot(max(err)<1e-6)
 }
 totals[[omit]] <- data.frame(omitted=omit,group=full$group[full$gsm==omit],genes=nrow(a$DFS),as.list(n),pooled_only=only)
 print(totals[[omit]])
 save_table(do.call(rbind,lapply(names(a),function(k)data.frame(contrast=k,a[[k]]))),omit)
 write.csv(do.call(rbind,totals),file.path(out,"array_counts.csv"),row.names=FALSE)
 gc()
}
for(s in unique(v$series)){
 message(Sys.time(),"  Controls ",s)
 x <- v[v$series==s & v$group!="DFU",];stopifnot(nrow(x)==6)
 m <- process(x); stopifnot(identical(rownames(m),ids))
 for(level in c("feature","gene")){
  b <- fit_matrix(if(level=="gene")collapse(m,idx) else m,x,TRUE)[[1]]
  names(b)[1] <- "identifier"
  b$rank_abs_t <- match(seq_len(nrow(b)),order(-abs(b$t),b$identifier))
  save_table(b,paste0(s,"_",level))
 }
}
for(level in c("feature","gene")){
 a <- read.csv(file.path(out,paste0("GSE68183_",level,".csv.gz")))
 b <- read.csv(file.path(out,paste0("GSE80178_",level,".csv.gz")))
 stopifnot(identical(a,b));message("Control identity ",level,": ",nrow(a))
}
writeLines(capture.output(sessionInfo()),file.path(out,"array_session.txt"))


