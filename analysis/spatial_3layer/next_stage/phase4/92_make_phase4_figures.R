# Reproducible Phase 4 aggregate figures; all panels use ggplot2 and PNG output.
# ---- Load plotting dependencies and repository-safe aggregate tables ----
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2)
result_dir <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
figure_dir <- normalizePath(args[2], winslash = "/", mustWork = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_minimal(base_size = 10) + theme(
  panel.grid.minor = element_blank(),
  plot.title.position = "plot",
  plot.margin = margin(8, 16, 8, 8)
))

# ---- Plot all frozen lineage/state counts across anonymous sections ----
counts <- read.csv(file.path(result_dir, "lineage_state_counts_by_section.csv"),
                   stringsAsFactors = FALSE)
counts$state_key <- interaction(counts$lineage, counts$state, sep = " | ", drop = TRUE)
p_counts <- ggplot(counts, aes(x = section_tag, y = state_key, fill = n_cells)) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_grid(lineage ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis_c(trans = "sqrt", name = "Cells") +
  labs(title = "Frozen lineage and state coverage", x = "Anonymous section", y = NULL) +
  theme(axis.text.y = element_text(size = 7), strip.text.y = element_text(angle = 0))
ggsave(file.path(figure_dir, "phase4_lineage_state_coverage.png"), p_counts,
       width = 10, height = 12, dpi = 300, bg = "white")

# ---- Plot source-signature gene coverage for full and held-out UCell scores ----
qc <- read.csv(file.path(result_dir, "task23_program_qc_all_lineages.csv"),
               stringsAsFactors = FALSE)
qc$score <- factor(qc$score, levels = rev(unique(qc$score)))
p_qc <- ggplot(qc, aes(x = coverage, y = score, color = lineage, shape = lineage)) +
  geom_point(size = 2) +
  facet_wrap(~lineage, scales = "free_y", ncol = 1) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = scales::percent_format()) +
  labs(title = "Detected genes retained per literature program", x = "Signature coverage",
       y = NULL, color = "Lineage", shape = "Lineage") +
  theme(axis.text.y = element_text(size = 6), legend.position = "none")
ggsave(file.path(figure_dir, "phase4_program_signature_coverage.png"), p_qc,
       width = 11, height = 13, dpi = 300, bg = "white")

# ---- Compare patient-held-out incremental prediction across programs ----
pred <- read.csv(file.path(result_dir, "task24_holdout_prediction_aggregate.csv"),
                 stringsAsFactors = FALSE)
pred <- pred[!is.na(pred$mean_delta_r2), ]
pred$state_adjust <- factor(tolower(as.character(pred$state_adjust)) == "true",
                            levels = c(FALSE, TRUE),
                            labels = c("Without frozen state", "With frozen state"))
p_pred <- ggplot(pred, aes(x = model, y = mean_delta_r2, group = model)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey50") +
  geom_boxplot(width = 0.65, outlier.size = 0.5, fill = "#80B1D3", color = "#245A78") +
  facet_grid(state_adjust ~ cohort) +
  labs(title = "Patient-held-out change in R-squared by model step",
       subtitle = "Each box summarizes literature-program outcomes across held-out patients",
       x = "Model step", y = "Incremental R-squared") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
ggsave(file.path(figure_dir, "phase4_patient_holdout_delta_r2.png"), p_pred,
       width = 10, height = 6, dpi = 300, bg = "white")

# ---- Plot threshold-specific paired-DE support without filling absent tests ----
coverage_files <- list.files(result_dir, pattern = "^task25_de_coverage_(30|50|100)\\.csv$",
                             full.names = TRUE)
coverage <- do.call(rbind, lapply(coverage_files, function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  d$threshold <- sub(".*_(30|50|100)\\.csv$", "\\1", basename(path))
  d
}))
coverage$threshold <- factor(coverage$threshold, levels = c("30", "50", "100"))
support <- aggregate(n_pairs ~ threshold, data = coverage,
                     FUN = function(value) sum(value >= 3))
support <- merge(data.frame(threshold = factor(c("30", "50", "100"),
                                               levels = c("30", "50", "100"))),
                 support, by = "threshold", all.x = TRUE)
support$n_pairs[is.na(support$n_pairs)] <- 0
p_de <- ggplot(support, aes(x = threshold, y = n_pairs)) +
  geom_col(width = 0.62, fill = "#1B9E77") +
  geom_text(aes(label = n_pairs), vjust = -0.45, size = 4) +
  labs(title = "Paired pseudobulk DE contrasts meeting patient support",
       subtitle = "A contrast is eligible only with at least three paired patients",
       x = "Minimum cells per library", y = "Eligible contrasts") +
  expand_limits(y = max(support$n_pairs) + 1) +
  theme(axis.text.x = element_text(angle = 0), legend.position = "none")
ggsave(file.path(figure_dir, "phase4_pseudobulk_support.png"), p_de,
       width = 12, height = 9, dpi = 300, bg = "white")

# ---- Summarize replicated descriptive ligand-receptor candidates by sender ----
lr_path <- file.path(result_dir, "task26_lr_support_ge3.csv")
if (file.exists(lr_path)) {
  lr <- read.csv(lr_path, stringsAsFactors = FALSE)
  lr$sender_geometry <- interaction(lr$sender_state, lr$geometry, sep = " | ", drop = TRUE)
  lr_count <- aggregate(ligand ~ sender_geometry, data = lr,
                        FUN = function(value) length(unique(value)))
  names(lr_count)[names(lr_count) == "ligand"] <- "n_ligands"
  p_lr <- ggplot(lr_count, aes(x = reorder(sender_geometry, n_ligands), y = n_ligands)) +
    geom_col(width = 0.68, fill = "#4C78A8") +
    geom_text(aes(label = n_ligands), hjust = -0.2, size = 3) +
    coord_flip(clip = "off") +
    labs(title = "Replicated descriptive LR candidates by myeloid sender",
         subtitle = "At least three independent patients; expression/opportunity screen only",
         x = NULL, y = "Distinct ligand genes") +
    expand_limits(y = max(lr_count$n_ligands) * 1.15) +
    theme(axis.text.y = element_text(size = 8))
  ggsave(file.path(figure_dir, "phase4_lr_candidate_support.png"), p_lr,
         width = 9, height = 7, dpi = 300, bg = "white")
}

# ---- Plot the anonymous distribution of training-only cNMF K choices ----
cnmf_k_path <- file.path(result_dir, "task25_cnmf_k_selection_aggregate.csv")
if (file.exists(cnmf_k_path)) {
  cnmf_k <- read.csv(cnmf_k_path, stringsAsFactors = FALSE)
  p_k <- ggplot(cnmf_k, aes(x = factor(selected_k), y = n_folds)) +
    geom_col(width = 0.62, fill = "#7A5195") +
    geom_text(aes(label = n_folds), vjust = -0.4, size = 4) +
    labs(title = "Training-only cNMF component selection",
         subtitle = "K selected by the official package silhouette in each training fold",
         x = "Selected K", y = "Number of folds") +
    expand_limits(y = max(cnmf_k$n_folds) + 1)
  ggsave(file.path(figure_dir, "phase4_cnmf_k_selection.png"), p_k,
         width = 7, height = 5, dpi = 300, bg = "white")
}

# ---- Record the plotting session for reproducibility ----
writeLines(capture.output(sessionInfo()), file.path(figure_dir, "plot_session.txt"))
