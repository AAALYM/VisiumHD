# Patient-paired DESeq2 on separately normalized native compartments.
.libPaths(c("C:/VisiumHD/analysis/R-library/part1", .libPaths()))
suppressPackageStartupMessages(library(DESeq2))
a <- commandArgs(trailingOnly=TRUE)
o <- a[1]
# Read directly from either the local intermediate or the published aggregate.
labels_file <- file.path(o, "pseudobulk_libraries.local.csv")
counts_file <- file.path(o, "pseudobulk_counts.local.csv.gz")
if (!file.exists(labels_file)) labels_file <- file.path(o, "pseudobulk_libraries.csv")
if (!file.exists(counts_file)) counts_file <- file.path(o, "pseudobulk_counts.csv.gz")
labels <- read.csv(labels_file)
x <- as.matrix(read.csv(gzfile(counts_file),row.names=1,check.names=FALSE))
excluded <- readLines("analysis/spatial_3layer/outputs/part1_cell_atlas/exclude_malignant_genes.txt")
x <- x[!rownames(x) %in% excluded,,drop=FALSE]
stopifnot(all(is.finite(x)),all(x>=0),all(x==floor(x)))

# Keep the denominator and patient pair gate fixed across compartment fits.
contrasts <- unique(labels[c("domain","target","scope","compartment")])
results_rows <- patient_rows <- status <- list()
cache <- new.env()
for(i in seq_len(nrow(contrasts))) {
  k <- contrasts[i,]
  z <- labels[labels$domain==k$domain & labels$target==k$target &
              labels$scope==k$scope & labels$compartment==k$compartment,]
  for(gate in c(30,50,100)) {
    m <- z[z$n_cells>=gate & z$umi>0,]
    t <- table(m$section_id, factor(m$contact_group,levels=c("Mal_only","Mye_high")))
    pairs <- rownames(t)[rowSums(t==1)==2]
    status[[length(status)+1L]] <- data.frame(k,min_cells=gate,n_pairs=length(pairs),
      patients=paste(pairs,collapse="|"),state=ifelse(length(pairs)>=3,"eligible","coverage_only"))
    if(length(pairs)<3) next
    m <- m[m$section_id %in% pairs,]
    m <- m[order(m$section_id,m$contact_group),]
    m$section_id <- factor(m$section_id)
    m$contact_group <- factor(m$contact_group,levels=c("Mal_only","Mye_high"))
    rownames(m) <- m$library
    v <- x[,m$library,drop=FALSE]
    # Preserve the frozen Phase 2 expression screen.
    v <- v[rowSums(v>=10)>=3,,drop=FALSE]
    key <- paste(m$library,collapse="|")
    if(!exists(key,envir=cache,inherits=FALSE)){
      message(k$domain," ",k$target," ",k$scope," ",k$compartment," ",gate)
      model <- tryCatch({
        dds <- DESeq(DESeqDataSetFromMatrix(v,m,~section_id+contact_group),sfType="poscounts",quiet=TRUE)
        r <- as.data.frame(results(dds,contrast=c("contact_group","Mye_high","Mal_only")))
        norm <- counts(dds,normalized=TRUE)
        pd <- do.call(rbind,lapply(pairs,function(s) {
          aa <- m$section_id==s & m$contact_group=="Mal_only"
          bb <- m$section_id==s & m$contact_group=="Mye_high"
          data.frame(section_id=s,gene=rownames(v),
            paired_log2ratio=log2(norm[,bb]+.5)-log2(norm[,aa]+.5),
            detected_reference=v[,aa]>0,detected_target=v[,bb]>0)
        }))
        r$gene <- rownames(r)
        r$ci_low <- r$log2FoldChange-qnorm(.975)*r$lfcSE
        r$ci_high <- r$log2FoldChange+qnorm(.975)*r$lfcSE
        list(result=r,patient=pd)
      },error=function(e) list(error=conditionMessage(e)))
      assign(key,model,envir=cache)
    }
    fit <- get(key,envir=cache,inherits=FALSE)
    if(!is.null(fit$error)){
      status[[length(status)]]$state <- "FAILED"
      message(fit$error)
      next
    }
    status[[length(status)]]$state <- "DONE"
    results_rows[[length(results_rows)+1L]] <- data.frame(k,min_cells=gate,n_pairs=length(pairs),fit$result)
    patient_rows[[length(patient_rows)+1L]] <- data.frame(k,min_cells=gate,fit$patient)
  }
}
write.csv(do.call(rbind,status),file.path(o,"contact_group_coverage.csv"),row.names=FALSE)
write.csv(do.call(rbind,results_rows),gzfile(file.path(o,"compartment_de.csv.gz")),row.names=FALSE)
write.csv(do.call(rbind,patient_rows),gzfile(file.path(o,"compartment_patient_effects.csv.gz")),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(o,"compartment_DE_session.txt"))
