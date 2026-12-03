# Exploratory patient-paired raw-count DE; no claim of adjusted contact causality.
# args: output_dir L1|L2 domain|any state ref target [min_cells] [--coverage-only]
a <- commandArgs(trailingOnly=TRUE)
coverage_only <- "--coverage-only" %in% a
a <- setdiff(a, "--coverage-only")
stopifnot(length(a)>=6, a[2] %in% c("L1","L2"), a[5]!=a[6])
out <- a[1]; layer <- a[2]; domain <- a[3]; state <- a[4]
ref <- a[5]; target <- a[6]; min_cells <- if(length(a)>6) as.integer(a[7]) else 30L
stopifnot(!is.na(min_cells), min_cells>0)
m <- read.csv(file.path(out,paste0(layer,"_bulk_meta.csv")),stringsAsFactors=FALSE)
m <- subset(m,state_fine==state & n_cells>=min_cells & total_umi>0)
if(layer=="L2") {
  m <- subset(m,domain==a[3])
  m$group <- m$contact_group
} else { m$group <- m$domain }
m <- m[m$group %in% c(ref,target),,drop=FALSE]
tab <- table(m$patient_id,m$group)
if(!all(c(ref,target) %in% colnames(tab))) stop("missing comparison group")
pairs <- rownames(tab)[tab[,ref]==1 & tab[,target]==1]
m <- m[m$patient_id %in% pairs,,drop=FALSE]
x <- read.csv(gzfile(file.path(out,paste0(layer,"_bulk_counts.csv.gz"))),row.names=1,check.names=FALSE)
counts <- as.matrix(x[,m$library,drop=FALSE])
stopifnot(all(is.finite(counts)),all(counts>=0),all(counts==floor(counts)))
counts <- counts[rowSums(counts>=10)>=3,,drop=FALSE]
if (coverage_only) {
  # Check the actual libraries and design without running differential expression.
  design <- if (length(pairs) >= 2) model.matrix(~factor(patient_id)+factor(group), m) else NULL
  cat("Paired patients:", length(pairs), "genes after screening:", nrow(counts),
      "design rank:", if (is.null(design)) NA else qr(design)$rank, "\n")
  quit(save="no", status=0)
}
suppressPackageStartupMessages(library(DESeq2))
safe <- function(s) gsub("[^A-Za-z0-9_.-]","_",s)
stem <- paste(safe(c(layer,domain,state,ref,target,min_cells)),collapse="__")
# Protect downstream output when a contrast is rerun.
destinations <- file.path(out, paste0(stem, c("__eligible.csv", "__DE.csv", "__patient_logratio.csv")))
if (any(file.exists(destinations))) stop("existing contrast output")
write.csv(m,file.path(out,paste0(stem,"__eligible.csv")),row.names=FALSE)
if(length(pairs)<3) stop("fewer than 3 independent paired patients; descriptive only")
m$patient_id <- factor(m$patient_id)
m$group <- factor(m$group,levels=c(ref,target))
rownames(m) <- m$library
dds <- DESeqDataSetFromMatrix(counts,m,design=~patient_id+group)
dds <- DESeq(dds,sfType="poscounts")
r <- as.data.frame(results(dds,contrast=c("group",target,ref)))
r$gene <- rownames(r)
norm <- counts(dds,normalized=TRUE)
d <- sapply(pairs,function(p) {
  log2(norm[,m$patient_id==p & m$group==target]+0.5) -
    log2(norm[,m$patient_id==p & m$group==ref]+0.5)
})
r$direction_agreement <- rowMeans(sign(d)==sign(r$log2FoldChange),na.rm=TRUE)
write.csv(r,file.path(out,paste0(stem,"__DE.csv")),row.names=FALSE)
write.csv(data.frame(gene=rownames(d),d,check.names=FALSE),file.path(out,paste0(stem,"__patient_logratio.csv")),row.names=FALSE)
