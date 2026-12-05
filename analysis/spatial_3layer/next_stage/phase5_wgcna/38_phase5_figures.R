# Purpose: draw compact, anonymous Phase 5 diagnostic summaries with native ggplot2.
# Figures use cohort-level tables only; no cell coordinates or patient identifiers are read.

# --- Load packages and command-line paths ---
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
result_dir <- args[[1]]
figure_dir <- args[[2]]
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# --- Network mode comparison ---
network <- read.csv(file.path(result_dir, "network_summary.csv"), stringsAsFactors = FALSE)
network <- network[!is.na(network$modules_excluding_grey), ]
network$fold <- factor(network$fold, levels = unique(network$fold))
network$expression_mode <- factor(network$expression_mode, levels = c("centered", "uncentered"))
p_network <- ggplot(network, aes(x = fold, y = modules_excluding_grey, fill = expression_mode)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.68, colour = "white", linewidth = 0.25) +
  facet_wrap(~lineage, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(centered = "#0072B2", uncentered = "#D55E00")) +
  scale_y_continuous(breaks = scales::breaks_pretty()) +
  labs(title = "WGCNA modules by held-out fold", x = NULL, y = "Non-grey modules", fill = "Expression mode") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "top", strip.text = element_text(face = "bold"))
ggsave(file.path(figure_dir, "network_module_counts.png"), p_network, width = 8, height = 5.5, dpi = 300)

# --- Metacell coverage across requested metacell sizes ---
metacell <- read.csv(file.path(result_dir, "metacell_summary.csv"), stringsAsFactors = FALSE)
metacell <- metacell[!is.na(metacell$coverage_fraction), ]
metacell$fold <- factor(metacell$fold, levels = unique(metacell$fold))
p_coverage <- ggplot(metacell, aes(x = factor(metacell_size), y = coverage_fraction, colour = fold, group = fold)) +
  geom_boxplot(aes(group = factor(metacell_size)), width = 0.38, outlier.shape = NA, fill = "#56B4E9", colour = "#2C3E50", alpha = 0.45) +
  geom_point(size = 1.6, colour = "#3C5488", alpha = 0.65) +
  facet_wrap(~lineage, ncol = 1) +
  scale_y_continuous(limits = c(0, 1), labels = scales::label_percent(accuracy = 1)) +
  scale_colour_brewer(palette = "Dark2") +
  labs(title = "Cell coverage by metacell size", x = "Cells per metacell", y = "Fraction represented") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "none", strip.text = element_text(face = "bold"))
ggsave(file.path(figure_dir, "metacell_coverage.png"), p_coverage, width = 8, height = 5.5, dpi = 300)

# --- Held-out same-cell module-score agreement across expression compartments ---
compartment <- read.csv(file.path(result_dir, "task31_compartment_summary.csv"), stringsAsFactors = FALSE)
if (nrow(compartment) > 0) {
  compartment$compartment <- factor(
    compartment$compartment,
    levels = c("retain_any_4", "retain_any_6", "random_any_2", "random_any_4", "random_any_6", "whole", "nuclear")
  )
  p_compartment <- ggplot(compartment, aes(x = compartment, y = heldout_score_rho, colour = module, group = module)) +
    geom_point(size = 2.2, position = position_dodge(width = 0.4), na.rm = TRUE) +
    facet_wrap(~lineage, ncol = 1) +
    scale_x_discrete(labels = c(retain_any_4 = "retain 4", retain_any_6 = "retain 6", random_any_2 = "random 2", random_any_4 = "random 4", random_any_6 = "random 6", whole = "whole-cell", nuclear = "nuclear")) +
    scale_y_continuous(limits = c(-1, 1)) +
    scale_colour_brewer(palette = "Dark2") +
    labs(title = "Held-out module-score agreement across compartments", x = NULL, y = "Spearman correlation", colour = "Module") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "top", strip.text = element_text(face = "bold"), axis.text.x = element_text(angle = 25, hjust = 1))
  ggsave(file.path(figure_dir, "compartment_score_concordance.png"), p_compartment, width = 9, height = 5.5, dpi = 300)
}

# --- Module-count stability over the three task-defined metacell sizes ---
size_sensitivity <- read.csv(file.path(result_dir, "network_size_sensitivity_summary.csv"), stringsAsFactors = FALSE)
baseline <- network[network$expression_mode == "centered", c("lineage", "fold", "modules_excluding_grey")]
baseline$metacell_size <- 25
size_sensitivity <- rbind(
  baseline,
  size_sensitivity[, c("lineage", "fold", "modules_excluding_grey", "metacell_size")]
)
size_sensitivity <- size_sensitivity[!is.na(size_sensitivity$modules_excluding_grey), ]
size_sensitivity$fold <- factor(size_sensitivity$fold, levels = unique(size_sensitivity$fold))
p_size <- ggplot(size_sensitivity, aes(x = metacell_size, y = modules_excluding_grey, colour = fold, group = fold)) +
  geom_line(linewidth = 0.55, alpha = 0.8) +
  geom_point(size = 1.8) +
  facet_wrap(~lineage, ncol = 1, scales = "free_y") +
  scale_x_continuous(breaks = c(20, 25, 30)) +
  scale_colour_brewer(palette = "Dark2") +
  labs(title = "Module counts by metacell size", x = "Cells per metacell", y = "Non-grey modules", colour = "Fold") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "right", strip.text = element_text(face = "bold"))
ggsave(file.path(figure_dir, "module_count_by_metacell_size.png"), p_size, width = 8, height = 5.5, dpi = 300)

# --- Official permutation preservation results; unresolved folds remain absent ---
# Zsummary and medianRank are the official WGCNA modulePreservation statistics.
# No interpretive cutoff is introduced here; grey/gold controls are excluded by the publisher.
preservation <- read.csv(file.path(result_dir, "module_preservation_summary.csv"), stringsAsFactors = FALSE)
completed <- preservation[preservation$status == "ok" & is.finite(preservation$Zsummary_pres), ]
if (nrow(completed) > 0) {
  completed$fold <- factor(completed$fold, levels = sprintf("Fold_%02d", seq_len(6)))
  completed$label <- paste(completed$module, paste0("n=", completed$module_size), sep = " | ")
  resolved <- unique(preservation[preservation$status %in% c("ok", "no_non_grey_modules"), c("lineage", "fold")])
  total <- nrow(unique(preservation[, c("lineage", "fold")]))
  p_preservation <- ggplot(completed, aes(x = fold, y = Zsummary_pres)) +
    geom_point(size = 2.5, colour = "#0072B2") +
    geom_text(aes(label = label), vjust = -0.8, size = 3) +
    facet_wrap(~lineage, ncol = 1, scales = "free_y") +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.12, 0.25))) +
    labs(title = "Held-out module preservation",
         subtitle = sprintf("Resolved folds: %d/%d; pending folds have no plotted value", nrow(resolved), total),
         x = NULL, y = "WGCNA Zsummary",
         caption = "200 permutations; training network fixed before held-out evaluation") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
  ggsave(file.path(figure_dir, "module_preservation.png"), p_preservation, width = 9, height = 5.5, dpi = 300)
}
