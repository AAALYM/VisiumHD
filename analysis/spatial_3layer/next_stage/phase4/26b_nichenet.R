# NicheNet activity is run only for one preselected, supported sender/receiver contrast.
# ---- Load the isolated Phase4 R library and the official NicheNet package ----
phase4_root <- Sys.getenv("VISIUMHD_ROOT", "C:/VisiumHD")
phase4_libraries <- file.path(phase4_root, "analysis", "R-library",
                              c("phase4", "part1", "part1-annotation", "visiumhd_seurat5"))
.libPaths(c(phase4_libraries, .libPaths()))
suppressPackageStartupMessages(library(nichenetr))
a<-commandArgs(TRUE);stopifnot(length(a)==4)
# ---- Read spatially supported ligands and paired-pseudobulk DE evidence ----
lr<-read.csv(a[1],stringsAsFactors=FALSE);de<-read.csv(a[2],stringsAsFactors=FALSE)
stopifnot(all(c("ligand","n_patients")%in%names(lr)),all(c("gene","padj","pvalue","log2FoldChange","baseMean","direction_agreement","frozen_scoring_gene")%in%names(de)))
stopifnot(!anyDuplicated(de$gene))
if("contrast"%in%names(de))stopifnot(length(unique(de$contrast))==1)
# ---- Load the frozen human ligand-target prior model ----
lt<-readRDS(a[3])
# ---- Keep expressed single-gene ligands and tested, nonfrozen targets ----
# Complex ligands are not single-gene NicheNet predictors; do not silently split.
lig<-intersect(unique(lr$ligand[lr$n_patients>=3 & !grepl("+",lr$ligand,fixed=TRUE)]),colnames(lt))
bg<-intersect(de$gene[is.finite(de$baseMean)&de$baseMean>0&is.finite(de$pvalue)],rownames(lt))
up<-intersect(de$gene[!is.na(de$padj)&de$padj<.05&de$log2FoldChange>=.5&de$direction_agreement>=.8],bg)
if("frozen_scoring_gene"%in%names(de))up<-setdiff(up,de$gene[de$frozen_scoring_gene%in%c(TRUE,"True","TRUE")])
if(length(up)<10||!length(lig))stop("BLOCKED: fewer than 10 supported target genes or no supported ligand")
# ---- Score only supported ligands against tested, expressed target genes ----
dir.create(a[4],recursive=TRUE,showWarnings=FALSE)
act<-predict_ligand_activities(geneset=up,background_expressed_genes=bg,ligand_target_matrix=lt,potential_ligands=lig)
write.csv(act,file.path(a[4],"ligand_activities.csv"),row.names=FALSE)
writeLines(up,file.path(a[4],"target_genes.txt"));writeLines(bg,file.path(a[4],"background_genes.txt"))
writeLines(capture.output(sessionInfo()),file.path(a[4],"session.txt"))
