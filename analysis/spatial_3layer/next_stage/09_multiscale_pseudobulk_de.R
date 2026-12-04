# Paired patient DE and leave-one-patient-out estimates from the frozen bulk libraries.
.libPaths(c("C:/VisiumHD/analysis/R-library/part1", .libPaths()))
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
bulk <- args[1]
out <- args[2]
coverage <- read.csv(file.path(args[3], "pseudobulk_pair_coverage.csv"))
markers <- read.csv("analysis/spatial_3layer/outputs/part1_cell_atlas/part1_marker_panel.csv")
panels <- read.csv("analysis/results/1108/v1201_summary/state_markers.csv")
full_panel <- setNames(strsplit(panels$markers, ", *"), paste(panels$lineage, panels$state))
blind <- readLines("analysis/spatial_3layer/outputs/part1_cell_atlas/exclude_blind_genes.txt")
ambient <- readLines("analysis/spatial_3layer/outputs/part1_cell_atlas/exclude_malignant_genes.txt")
primary <- c("L1|Proliferation|D4_ProliferativeCore|D6_FibroticECM",
 "L1|Proliferation|D3_ReactiveIFN|D4_ProliferativeCore",
 "L1|Proliferation|D3_ReactiveIFN|D6_FibroticECM",
 "L1|OPC_like|D2_Perivascular_MVP|D4_ProliferativeCore",
 "L2|Proliferation|D4_ProliferativeCore", "L2|Proliferation|D6_FibroticECM")
coverage$priority <- ifelse(coverage$layer == "L1",
  with(coverage, paste(layer, state_fine, reference, target, sep = "|")),
  with(coverage, paste(layer, state_fine, domain, sep = "|"))) %in% primary

# Match the starter workflow's count screen, poscounts normalization and paired design.
fit <- function(x, m, screening = TRUE) {
  m$patient_id <- factor(m$patient_id)
  m$group <- factor(m$group, levels = c("ref", "target"))
  rownames(m) <- m$library
  x <- x[, m$library, drop = FALSE]
  stopifnot(all(is.finite(x)), all(x >= 0), all(x == floor(x)))
  if (screening) x <- x[rowSums(x >= 10) >= 3, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(x, m, ~patient_id + group)
  dds <- DESeq(dds, sfType = "poscounts", quiet = TRUE)
  list(res = as.data.frame(results(dds, contrast = c("group", "target", "ref"))),
       norm = counts(dds, normalized = TRUE))
}
de_tables <- list()
effects <- list()
logs <- list()
for (layer in c("L1", "L2")) {
  md <- read.csv(file.path(bulk, paste0(layer, "_bulk_meta.csv")))
  mat <- as.matrix(read.csv(gzfile(file.path(bulk, paste0(layer, "_bulk_counts.csv.gz"))),
                            row.names = 1, check.names = FALSE))
  # Same tested background as the Part 1 malignant analysis.
  mat <- mat[!rownames(mat) %in% union(blind, ambient), , drop = FALSE]
  cache <- new.env()
  for (i in which(coverage$layer == layer & coverage$n_paired_patients >= 3)) {
    row <- coverage[i, ]
    m <- md[md$state_fine == row$state_fine & md$n_cells >= row$min_cells & md$total_umi > 0, ]
    if (layer == "L2") m <- m[m$domain == row$domain, ]
    g <- if (layer == "L1") m$domain else m$contact_group
    m$group <- ifelse(g == row$target, "target", ifelse(g == row$reference, "ref", NA))
    m <- m[!is.na(m$group), ]
    tab <- table(m$patient_id, m$group)
    pairs <- rownames(tab)[tab[, "ref"] == 1 & tab[, "target"] == 1]
    stopifnot(length(pairs) == row$n_paired_patients)
    m <- m[m$patient_id %in% pairs, ]
    id <- paste(layer, row$domain, row$state_fine, row$reference, row$target, sep = "|")
    key <- paste(m$library, m$group, collapse = "|")
    if (!exists(key, envir = cache, inherits = FALSE)) {
      message(id, " (", row$min_cells, " cells)")
      z <- tryCatch({
        z <- fit(mat, m)
        n <- z$norm
        genes <- rownames(n)
        # Refit from the same gene universe, with normalization and dispersion re-estimated.
        loo <- lapply(pairs, function(p) tryCatch(
          fit(mat[genes, , drop = FALSE], m[m$patient_id != p, ], FALSE)$res$log2FoldChange,
          error = function(e) { message("LOO ", p, ": ", conditionMessage(e)); rep(NA_real_, length(genes)) }))
        direction <- lapply(pairs, function(p) log2(n[,m$patient_id == p & m$group == "target"] + .5) -
                                              log2(n[,m$patient_id == p & m$group == "ref"] + .5))
        z$effects <- do.call(rbind, lapply(seq_along(pairs), function(k)
          data.frame(gene = genes, patient_alias = pairs[k], paired_log2ratio = direction[[k]],
                     leave_out_log2fc = loo[[k]])))
        z
      }, error = function(e) list(error = conditionMessage(e)))
      assign(key, z, envir = cache)
    }
    z <- get(key, envir = cache, inherits = FALSE)
    if (!is.null(z$error)) {
      logs[[length(logs)+1L]] <- data.frame(contrast = id, min_cells = row$min_cells,
        state = "FAILED", reason = z$error)
      next
    }
    r <- z$res
    r$gene <- rownames(r)
    r$ci_low <- r$log2FoldChange - qnorm(.975)*r$lfcSE
    r$ci_high <- r$log2FoldChange + qnorm(.975)*r$lfcSE
    pool <- union(full_panel[[paste("Malignant", row$state_fine)]],
                  markers$gene[markers$final_lineage == "Malignant" & markers$anchor_state == row$state_fine])
    r$anchor_state_marker <- r$gene %in% pool
    # Flag the known atlas-wide input panel separately from the state-specific marker flag.
    r$atlas_program_marker <- r$gene %in% unique(unlist(full_panel))
    r$candidate <- !is.na(r$padj) & r$padj < .05 & abs(r$log2FoldChange) >= .5
    de_tables[[length(de_tables)+1L]] <- data.frame(layer, contrast = id, min_cells = row$min_cells,
      n_pairs = length(pairs), priority = row$priority, r)
    effects[[length(effects)+1L]] <- data.frame(contrast = id, min_cells = row$min_cells, z$effects)
    logs[[length(logs)+1L]] <- data.frame(contrast = id, min_cells = row$min_cells,
      state = "DONE", reason = "")
  }
}
all <- do.call(rbind, de_tables)
for (layer in c("L1", "L2")) write.csv(all[all$layer == layer, ],
  gzfile(file.path(out, if (layer == "L1") "layer1_de_results.csv.gz" else "layer2_de_results.csv.gz")),
  row.names = FALSE)
write.csv(do.call(rbind,effects),gzfile(file.path(out,"layer1_layer2_patient_effects.csv.gz")),row.names=FALSE)
write.csv(do.call(rbind,logs),file.path(out,"de_execution.csv"),row.names=FALSE)
write.csv(coverage,file.path(out,"de_coverage.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"de_session.txt"))
