# Statistical unit = independent patient pseudobulk, not cells.
# ---- Load the isolated Phase4 and DESeq2 libraries ----
phase4_root <- Sys.getenv("VISIUMHD_ROOT", "C:/VisiumHD")
phase4_libraries <- file.path(phase4_root, "analysis", "R-library",
                              c("phase4", "part1", "part1-annotation", "visiumhd_seurat5"))
.libPaths(c(phase4_libraries, .libPaths()))
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(TRUE)
stopifnot(length(args)>=4)
frozen <- if(grepl("\\.csv$",args[4],ignore.case=TRUE)) {
  marker_table <- read.csv(args[4],stringsAsFactors=FALSE)
  if("gene"%in%names(marker_table)) as.character(marker_table$gene) else as.character(marker_table[[1]])
} else scan(args[4],what=character(),quiet=TRUE)
frozen <- unique(c(frozen,"FCGBP","CD74"))
ambient <- character()
if(length(args)>=5) ambient <- scan(args[5],what=character(),quiet=TRUE)
# ---- Read pseudobulk metadata and integer count matrix ----
dir.create(args[2], recursive=TRUE, showWarnings=FALSE)
threshold <- as.integer(args[3])
m <- read.csv(file.path(args[1],"libraries.local.csv"), stringsAsFactors=FALSE)
x <- as.matrix(read.csv(gzfile(file.path(args[1],"counts.local.csv.gz")),row.names=1,check.names=FALSE))
stopifnot(all(x>=0), all(x==floor(x)), !anyDuplicated(m$library))
# ---- Fit only paired patient contrasts meeting the requested cell threshold ----
res <- list();qc <- list();effects <- list();loo <- list()
for (k in unique(paste(m$contrast,m$domain,m$state_fine,sep="|"))) {
  z <- m[paste(m$contrast,m$domain,m$state_fine,sep="|")==k & m$n_cells>=threshold & m$umi>0,]
  ref <- if(startsWith(k,"lineage|")) "Mal_only" else "zero"
  target <- if(startsWith(k,"lineage|")) "Mye_high" else "high"
  t <- table(z$section_id,z$group)
  pairs <- if(all(c(ref,target)%in%colnames(t))) rownames(t)[t[,ref]==1 & t[,target]==1] else character()
  qc[[length(qc)+1]] <- data.frame(contrast=k,threshold=threshold,n_pairs=length(pairs),status=if(length(pairs)>=3) "eligible" else "descriptive_only")
  if(length(pairs)<3) next
  z <- z[z$section_id%in%pairs,]; rownames(z)<-z$library
  z$section_id<-factor(z$section_id); z$group<-factor(z$group,levels=c(ref,target))
  y <- x[,z$library,drop=FALSE]; y<-y[rowSums(y>=10)>=3,,drop=FALSE]
  y <- y[!rownames(y)%in%ambient,,drop=FALSE]
  if(!nrow(y))next
  fit <- function(y,z) DESeq(DESeqDataSetFromMatrix(y,z,~section_id+group),sfType="poscounts",quiet=TRUE)
  d<-tryCatch(fit(y,z),error=function(e){message(k,": ",e$message);NULL})
  if(is.null(d)) {qc[[length(qc)]]$status<-"FAILED";next}
  r<-as.data.frame(results(d,contrast=c("group",target,ref)))
  r$gene<-rownames(r);r$frozen_scoring_gene<-r$gene%in%frozen;r$contrast<-k;r$n_pairs<-length(pairs);r$min_cells<-threshold
  r$ci_low<-r$log2FoldChange-1.96*r$lfcSE;r$ci_high<-r$log2FoldChange+1.96*r$lfcSE
  n<-counts(d,normalized=TRUE)
  delta<-sapply(pairs,function(p) log2(n[,z$section_id==p & z$group==target]+.5)-log2(n[,z$section_id==p & z$group==ref]+.5))
  r$direction_agreement<-rowMeans(sign(delta)==sign(r$log2FoldChange),na.rm=TRUE)
  for(p in pairs) {
    effects[[length(effects)+1]]<-data.frame(contrast=k,gene=rownames(n),section_id=p,effect=delta[,p])
    zz<-droplevels(z[z$section_id!=p,])
    dd<-tryCatch(fit(y[,zz$library,drop=FALSE],zz),error=function(e)NULL)
    if(!is.null(dd)) {
      rr<-results(dd,contrast=c("group",target,ref))
      loo[[length(loo)+1]]<-data.frame(contrast=k,gene=rownames(rr),heldout=p,lfc=rr$log2FoldChange)
    }
  }
  res[[length(res)+1]]<-r
  qc[[length(qc)]]$status<-"DONE"
}
# ---- Save full DESeq2 results, patient effects, leave-one-patient-out fits, and QC ----
save_table<-function(v,name) if(length(v))write.csv(do.call(rbind,v),gzfile(file.path(args[2],paste0(name,"_",threshold,".csv.gz"))),row.names=FALSE)
save_table(res,"de");save_table(effects,"patient_effects");save_table(loo,"loo");save_table(qc,"coverage")
write.csv(data.frame(gene=ambient, excluded_from_malignant_de=TRUE),file.path(args[2],"ambient_gene_exclusions.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(args[2],"session.txt"))
