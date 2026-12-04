# Statistical unit = independent patient pseudobulk, not cells.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(TRUE)
stopifnot(length(args)>=4)
frozen <- unique(c(scan(args[4],what=character(),quiet=TRUE),"FCGBP","CD74"))
dir.create(args[2], recursive=TRUE, showWarnings=FALSE)
threshold <- as.integer(args[3])
m <- read.csv(file.path(args[1],"libraries.local.csv"), stringsAsFactors=FALSE)
x <- as.matrix(read.csv(gzfile(file.path(args[1],"counts.local.csv.gz")),row.names=1,check.names=FALSE))
stopifnot(all(x>=0), all(x==floor(x)), !anyDuplicated(m$library))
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
save_table<-function(v,name) if(length(v))write.csv(do.call(rbind,v),gzfile(file.path(args[2],paste0(name,"_",threshold,".csv.gz"))),row.names=FALSE)
save_table(res,"de");save_table(effects,"patient_effects");save_table(loo,"loo");save_table(qc,"coverage")
writeLines(capture.output(sessionInfo()),file.path(args[2],"session.txt"))
