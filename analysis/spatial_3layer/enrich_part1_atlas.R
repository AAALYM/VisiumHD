# Pathway analysis with the official clusterProfiler GSEA, ORA and GO simplify.
# clusterProfiler: Wu et al. 2021, doi:10.1016/j.xinn.2021.100141.
.libPaths(c("C:/VisiumHD/analysis/R-library/part1-annotation",
            "C:/VisiumHD/analysis/R-library/part1",
            "C:/VisiumHD/r/envs/nichede-official/lib/R/library", .libPaths()))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
# Use the official serial backend; the data and statistical algorithm are identical.
BiocParallel::register(BiocParallel::SerialParam())
project <- "C:/VisiumHD/analysis/results/1108"
out <- "C:/VisiumHD/analysis/spatial_3layer/outputs/part1_cell_atlas"
gmt_path <- list.files(project, pattern = "c2[.]cp[.]kegg_legacy[.]v.*[.]gmt$", recursive = TRUE,
                       full.names = TRUE)
stopifnot(length(gmt_path) == 1L)
# The frozen MSigDB KEGG collection uses gene symbols as keys.
sets <- list(KEGG = read.gmt(gmt_path), Hallmark = read.gmt(
  list.files(dirname(gmt_path), pattern = "^h[.]all[.].*[.]gmt$", full.names = TRUE)))
de <- read.csv(gzfile(file.path(out, "part1_de_all.csv.gz")))
pairs <- c(Reactive_astrocyte_like = "Homeostatic_astrocyte_like",
           Inhibitory_like = "Excitatory_like")

tag <- function(result, lineage, state, collection, method, simplified = FALSE) {
  if (is.null(result) || nrow(as.data.frame(result)) == 0L) return(NULL)
  mutate(as.data.frame(result), lineage = lineage, state = state,
         collection = collection, method = method, simplified = simplified, .before = 1)
}
reduce_go <- function(result) {
  if (is.null(result) || nrow(as.data.frame(result)) == 0L) return(NULL)
  # Prune redundant significant terms only, using the requested 0.7 cutoff.
  result@result <- result@result[!is.na(result@result$p.adjust) & result@result$p.adjust < .05, ]
  if (nrow(result@result) == 0L) return(NULL)
  simplify(result, cutoff = .7, semData = go_similarity)
}
gsea_rows <- ora_rows <- list()
shard <- Sys.getenv("PART1_ENRICH_SHARD")
shard_count <- as.integer(Sys.getenv("PART1_ENRICH_SHARDS", "1"))
shard_path <- function(i) file.path(out, sprintf(".part1_enrich_shard_%d.rds", i))
contrasts <- split(de, interaction(de$lineage, de$target, drop = TRUE))
if (shard != "collect") {
  # Semantic similarity is initialized once per worker, and contrasts are independent.
  go_similarity <- GOSemSim::godata(annoDb = org.Hs.eg.db, ont = "BP", computeIC = FALSE)
  if (nzchar(shard)) {
    contrasts <- contrasts[seq.int(as.integer(shard), length(contrasts), by = shard_count)]
  }
}
for (sub in if (shard == "collect") list() else contrasts) {
  lineage <- sub$lineage[1]
  state <- sub$target[1]
  message(lineage, " / ", state)
  # Wald statistics rank all eligible genes. ORA uses the separately tested background.
  ranked <- sub[is.finite(sub$stat) & !is.na(sub$pvalue), ]
  stat <- sort(setNames(ranked$stat, ranked$gene), decreasing = TRUE)
  universe <- sub$gene[!is.na(sub$pvalue)]
  up <- sub$gene[!is.na(sub$padj) & sub$padj < .05 & sub$log2FoldChange > .5]
  down <- sub$gene[!is.na(sub$padj) & sub$padj < .05 & sub$log2FoldChange < -.5]
  ref <- unname(pairs[state])
  # The two paired states share the same GSEA fit with opposite NES directions.
  go <- gseGO(stat, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
              pvalueCutoff = 1, verbose = FALSE)
  for (entry in list(list(go, "GO-BP", FALSE), list(reduce_go(go), "GO-BP", TRUE))) {
    gsea_rows[[length(gsea_rows) + 1L]] <- tag(entry[[1]], lineage, state, entry[[2]], "GSEA", entry[[3]])
  }
  for (collection in names(sets)) {
    result <- GSEA(stat, TERM2GENE = sets[[collection]], pvalueCutoff = 1, verbose = FALSE)
    gsea_rows[[length(gsea_rows) + 1L]] <- tag(result, lineage, state, collection, "GSEA")
  }
  # For the paired lineages, significant decreases are increases in the named reference state.
  lists <- setNames(list(up), state)
  if (!is.na(ref)) lists[[ref]] <- down
  for (label in names(lists)) {
    hits <- lists[[label]]
    if (!length(hits)) next
    go <- enrichGO(hits, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
                   universe = universe, pvalueCutoff = 1, qvalueCutoff = 1)
    ora_rows[[length(ora_rows) + 1L]] <- tag(go, lineage, label, "GO-BP", "ORA")
    ora_rows[[length(ora_rows) + 1L]] <- tag(reduce_go(go), lineage, label, "GO-BP", "ORA", TRUE)
    for (collection in names(sets)) {
      result <- enricher(hits, TERM2GENE = sets[[collection]], universe = universe,
                         pvalueCutoff = 1, qvalueCutoff = 1)
      ora_rows[[length(ora_rows) + 1L]] <- tag(result, lineage, label, collection, "ORA")
    }
  }
}
gsea <- bind_rows(gsea_rows)
ora <- bind_rows(ora_rows)
if (shard == "collect") {
  # Merge exact per-contrast outputs. FDR adjustment already took place within each contrast.
  pieces <- lapply(seq_len(shard_count), function(i) readRDS(shard_path(i)))
  gsea <- bind_rows(lapply(pieces, "[[", "gsea"))
  ora <- bind_rows(lapply(pieces, "[[", "ora"))
} else if (nzchar(shard)) {
  saveRDS(list(gsea = gsea, ora = ora), shard_path(as.integer(shard)))
  quit(save = "no", status = 0)
}
write.csv(gsea, gzfile(file.path(out, "part1_gsea.csv.gz")), row.names = FALSE)
write.csv(ora, gzfile(file.path(out, "part1_ora.csv.gz")), row.names = FALSE)

# Write observed NES/FDR values and a readable top-term comparison.
reversed <- filter(gsea, state %in% names(pairs)) |>
  mutate(state = unname(pairs[state]), NES = -NES)
compare <- bind_rows(gsea, reversed)
raw <- filter(compare, !simplified)
matrix <- raw |>
  select(lineage, collection, ID, Description, state, NES, FDR = p.adjust) |>
  pivot_wider(names_from = state, values_from = c(NES, FDR))
write.csv(matrix, file.path(out, "part1_pathway_nes_fdr_matrix.csv"), row.names = FALSE)
top <- filter(compare, (collection == "GO-BP" & simplified) | collection == "KEGG",
              p.adjust < .05, NES > 0) |>
  group_by(lineage, state) |> arrange(p.adjust, desc(NES), .by_group = TRUE) |>
  slice_head(n = 5) |> ungroup()
write.csv(top, file.path(out, "part1_top_pathways.csv"), row.names = FALSE)
top_by_collection <- filter(compare,
  (collection == "GO-BP" & simplified) | collection %in% c("KEGG", "Hallmark"),
  p.adjust < .05, NES > 0) |>
  group_by(lineage, state, collection) |> arrange(p.adjust, desc(NES), .by_group = TRUE) |>
  slice_head(n = 5) |> ungroup()
write.csv(top_by_collection, file.path(out, "part1_top_pathways_by_collection.csv"), row.names = FALSE)

# Plot the selected positive terms across every available state within each lineage.
lineages <- c("Malignant", "Myeloid", "Vascular_Stromal", "Astrocyte", "Neuron")
for (lineage_name in lineages) {
  chosen <- filter(top, lineage == lineage_name) |> distinct(collection, ID, Description)
  sub <- filter(raw, lineage == lineage_name) |> semi_join(chosen, by = c("collection", "ID"))
  if (!nrow(sub)) {
    # An empty result is recorded explicitly rather than replaced with arbitrary pathways.
    plot <- ggplot() + annotate("text", x = 0, y = 0,
      label = "No positive GO-BP or KEGG pathways passed FDR < 0.05") +
      theme_void() + labs(title = lineage_name)
  } else {
    order <- paste(chosen$collection, chosen$Description, sep = "  ")
    sub <- mutate(sub, pathway = factor(paste(collection, Description, sep = "  "),
                                       levels = rev(unique(order))),
                  significance = -log10(pmax(p.adjust, .Machine$double.xmin)))
    plot <- ggplot(sub, aes(state, pathway, size = significance, fill = NES)) +
      geom_point(shape = 21, colour = "#00000000", stroke = 0) +
      geom_point(data = filter(sub, p.adjust < .05), shape = 21, colour = "grey20", stroke = .25) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B") +
      scale_size_area(max_size = 6, name = "-log10(FDR)") +
      labs(title = lineage_name, x = NULL, y = NULL) +
      theme_minimal(base_size = 10) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1),
            panel.grid.minor = element_blank(), legend.position = "right")
  }
  ggsave(file.path(out, paste0("pathways_", lineage_name, ".png")), plot, width = 13,
         height = max(4, 2 + .24 * nrow(chosen)), dpi = 300, bg = "white")
}
