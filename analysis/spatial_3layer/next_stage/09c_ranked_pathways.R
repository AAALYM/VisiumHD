# Full ranked GSEA with the same MSigDB release used in Part 1.
.libPaths(c("C:/VisiumHD/analysis/R-library/part1-annotation",
  "C:/VisiumHD/analysis/R-library/part1","C:/VisiumHD/r/envs/nichede-official/lib/R/library",.libPaths()))
suppressPackageStartupMessages({library(fgsea); library(BiocParallel); library(dplyr)})
args <- commandArgs(trailingOnly=TRUE)
out <- args[1]
mode <- if(length(args)>1) args[2] else "whole_cell"
# Seed deterministically derived from the first five hexadecimal digits of c2d880a.
set.seed(strtoi("c2d88",16))
prefix <- "analysis/results/1108"
files <- c(GO_BP="^c5[.]go[.]bp[.]v2026[.]2[.]Hs[.]symbols[.]gmt$",
           KEGG="^c2[.]cp[.]kegg_legacy[.]v2026[.]2[.]Hs[.]symbols[.]gmt$",
           Hallmark="^h[.]all[.]v2026[.]2[.]Hs[.]symbols[.]gmt$")
sets <- lapply(files,function(pattern){
  path <- list.files(prefix,pattern=pattern,recursive=TRUE,full.names=TRUE)
  stopifnot(length(path)==1)
  gmtPathways(path)
})
if (mode=="whole_cell") {
  d <- bind_rows(lapply(c("layer1","layer2"), function(layer)
    read.csv(gzfile(file.path(out,paste0(layer,"_de_results.csv.gz"))))))
  d <- d[d$min_cells==30,]
} else {
  d <- read.csv(gzfile(file.path(out,"interface_de_adjusted.csv.gz")))
  # Exclude the full frozen marker panel for the interface functional sensitivity.
  markers <- read.csv("analysis/spatial_3layer/outputs/part1_cell_atlas/part1_marker_panel.csv")
  d <- d[!d$gene %in% markers$gene, ]
}
rows <- list()
for (contrast in unique(d$contrast)) {
  x <- d[d$contrast==contrast & is.finite(d$stat),]
  stats <- sort(setNames(x$stat,x$gene),decreasing=TRUE)
  stopifnot(!anyDuplicated(names(stats)))
  for (collection in names(sets)) {
    # Part 1 pathway-size limits and full tested Wald-score background.
    z <- fgseaMultilevel(sets[[collection]],stats,minSize=10,maxSize=500,
                         BPPARAM=SerialParam())
    z$leadingEdge <- vapply(z$leadingEdge,paste,collapse="|",FUN.VALUE=character(1))
    rows[[length(rows)+1L]] <- mutate(as.data.frame(z),contrast=contrast,collection=collection)
  }
}
name <- if(mode=="whole_cell") "layer1_layer2_enrichment.csv" else "interface_pathway_enrichment.csv"
write.csv(bind_rows(rows),file.path(out,name),row.names=FALSE)
if(mode=="whole_cell") {
  both <- bind_rows(rows) |> select(contrast,collection,pathway,NES,padj) |>
    tidyr::pivot_wider(names_from=contrast,values_from=c(NES,padj))
  write.csv(both,file.path(out,"layer1_layer2_pathway_comparison.csv"),row.names=FALSE)
}
