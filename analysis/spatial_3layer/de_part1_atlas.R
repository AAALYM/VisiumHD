# DESeq2 Wald DE on paired section pseudobulks.
# Method: Love et al. 2014, doi:10.1186/s13059-014-0550-8.
.libPaths(c("C:/VisiumHD/analysis/R-library/part1", .libPaths(),
            "C:/VisiumHD/r/envs/nichede-official/lib/R/library"))
suppressPackageStartupMessages(library(DESeq2))
out <- "C:/VisiumHD/analysis/spatial_3layer/outputs/part1_cell_atlas"
meta <- read.csv(file.path(out, "pseudobulk_samples.csv"))
counts <- as.matrix(read.csv(file.path(out, "pseudobulk_counts.csv"), row.names = 1))
blind <- readLines(file.path(out, "exclude_blind_genes.txt"))
malignant_excluded <- readLines(file.path(out, "exclude_malignant_genes.txt"))
all_meta <- meta
meta <- meta[meta$n_cells >= 30, ]  # Section-state floor specified in the request.
meta <- meta[!is.na(meta$state_de) & nzchar(meta$state_de), ]
audit_only <- "--audit-only" %in% commandArgs(trailingOnly = TRUE)
if (audit_only) old_de <- read.csv(gzfile(file.path(out, "part1_de_all.csv.gz")))
fit <- function(lineage, target, a, b) {
  # Retain complete section pairs and pool all eligible rest states in each section.
  secs <- sort(intersect(a$section_id, b$section_id))
  status <- data.frame(lineage, target, n_pairs = length(secs),
                       sections = paste(secs, collapse = "|"))
  if (length(secs) < 2L) {
    # An intercept, a condition and a section block require residual degrees of freedom.
    status$status <- "insufficient_paired_sections"
    return(list(status = status))
  }
  pooled <- function(rows) {
    vapply(secs, function(sec) rowSums(counts[, rows$library[rows$section_id == sec], drop = FALSE]),
           numeric(nrow(counts)))
  }
  matrix <- cbind(pooled(b), pooled(a))
  rownames(matrix) <- rownames(counts)
  colnames(matrix) <- paste(rep(c("ref", "test"), each = length(secs)), secs, sep = "_")
  design <- data.frame(section = factor(rep(secs, 2)), group = factor(rep(c("ref", "test"),
    each = length(secs))), row.names = colnames(matrix))
  excluded <- if (lineage == "Malignant") malignant_excluded else blind
  keep <- !rownames(matrix) %in% excluded & rowSums(matrix) > 0
  dds <- DESeqDataSetFromMatrix(matrix[keep, , drop = FALSE], design, ~ section + group)
  if (audit_only) {
    # Inspect the leading genes section by section after the same library normalization.
    dds <- estimateSizeFactors(dds, type = "poscounts")
    fitted <- old_de[old_de$lineage == lineage & old_de$target == target &
                        !is.na(old_de$padj) & old_de$padj < .05, ]
    fitted <- head(fitted[order(fitted$padj, -abs(fitted$stat)), ], 10)
    y <- DESeq2::counts(dds, normalized = TRUE)[fitted$gene, , drop = FALSE]
    effects <- log2(1 + y[, seq_along(secs) + length(secs), drop = FALSE]) -
      log2(1 + y[, seq_along(secs), drop = FALSE])
    audit <- data.frame(lineage, target, gene = fitted$gene, pooled_log2fc = fitted$log2FoldChange,
                        agreeing_sections = rowSums(sign(effects) == sign(fitted$log2FoldChange)),
                        n_pairs = length(secs), effects, check.names = FALSE)
    names(audit)[seq_along(secs) + 6] <- secs
    return(list(audit = audit))
  }
  dds <- DESeq(dds, sfType = "poscounts", quiet = TRUE)
  # Match the user's FDR threshold during independent filtering.
  de <- as.data.frame(results(dds, contrast = c("group", "test", "ref"), alpha = .05))
  de <- data.frame(lineage, target, gene = rownames(de), de, row.names = NULL)
  hit <- !is.na(de$padj) & de$padj < .05
  status$status <- "fit"
  status$n_tested <- sum(is.finite(de$stat))
  status$n_up <- sum(hit & de$log2FoldChange > 0)
  status$n_down <- sum(hit & de$log2FoldChange < 0)
  status$top10 <- paste(head(de$gene[order(de$padj, -abs(de$stat))][seq_len(sum(hit))], 10),
                        collapse = "|")
  list(status = status, de = de)
}

# Multistate contrasts use one versus the within-lineage polarized pool.
fits <- list()
for (lineage in c("Malignant", "Myeloid", "Vascular_Stromal", "Astrocyte", "Neuron",
                  "Oligodendrocyte")) {
  sub <- meta[meta$final_lineage == lineage, ]
  targets <- switch(lineage, Astrocyte = "Reactive_astrocyte_like",
                   Neuron = "Inhibitory_like", Oligodendrocyte = "Mature_OL_like",
                   sort(unique(sub$state_de)))
  for (target in targets) {
    a <- sub[sub$state_de == target, ]
    b <- sub[sub$state_de != target, ]
    if (lineage == "Oligodendrocyte") {
      # The reference is the whole five-lineage pool, including unresolved cells.
      b <- all_meta[all_meta$final_lineage != lineage, ]
    }
    message(lineage, " / ", target)
    fits[[length(fits) + 1L]] <- fit(lineage, target, a, b)
  }
}
if (audit_only) {
  audit <- dplyr::bind_rows(lapply(fits, "[[", "audit"))
  write.csv(audit, file.path(out, "part1_de_top_genes_section_direction.csv"), row.names = FALSE)
} else {
  summaries <- dplyr::bind_rows(lapply(fits, "[[", "status"))
  write.csv(summaries, file.path(out, "part1_de_summary.csv"), row.names = FALSE)
  all_de <- dplyr::bind_rows(lapply(fits, "[[", "de"))
  write.csv(all_de, gzfile(file.path(out, "part1_de_all.csv.gz")), row.names = FALSE)
}
