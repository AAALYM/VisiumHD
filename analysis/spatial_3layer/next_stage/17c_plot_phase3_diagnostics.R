# Visualize calibration, matched-face balance and matched random-bin controls.
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
root <- args[[1]]
out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# For each simulation depth, show estimates and conditional profile intervals.
x <- unique(read.csv(file.path(root, "mixture_v2", "mixture_simulation_qc.csv"))[
  c("truth", "depth", "estimate", "lo", "hi")])
p <- ggplot(x, aes(truth, estimate, ymin = lo, ymax = hi)) +
  geom_abline(colour = "grey55") +
  geom_pointrange(colour = "#226B8C") +
  facet_wrap(~depth, labeller = label_both) +
  coord_fixed() +
  labs(x = "Simulated donor fraction", y = "Fitted donor fraction") +
  theme_bw()
ggsave(file.path(out, "mixture_simulation_calibration.png"), p, width = 7.5, height = 4, dpi = 300)

# Show the absolute standardized imbalance before and after each matching rule.
balance <- do.call(rbind, lapply(c("area", "depth"), function(rule) {
  x <- read.csv(file.path(root, paste0("match_", rule), "mixture_matching_balance.csv"))
  x$rule <- rule
  x
}))
balance <- subset(balance, is.finite(SMD))
balance$metric <- factor(balance$metric,
  levels = c("interface_area_um2", "n_bins", "distance_to_nucleus", "interface_length", "raw_matrix_umi"),
  labels = c("Area", "Spatial bins", "Nuclear distance", "Face length", "RNA molecules"))
p <- ggplot(balance, aes(abs(SMD), metric, fill = status)) +
  geom_boxplot(outlier.alpha = .35) +
  facet_wrap(~rule, labeller = label_both) +
  scale_fill_manual(values = c(before = "#AAA9A5", after = "#378883")) +
  labs(x = "Absolute standardized mean difference", y = NULL, fill = "Matching") +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(out, "mixture_matching_balance.png"), p, width = 8, height = 4, dpi = 300)

# Compare true removal with removal of the same number of randomly chosen bins.
effect <- read.csv(file.path(root, "libraries", "effect_attenuation.csv"))
effect <- subset(effect, gene %in% c("FCGBP", "CD74") & min_cells == 30 &
  grepl("^(retain|random)_mye_", target) & compartment == target)
effect$width <- as.integer(sub(".*_", "", effect$target))
effect$removal <- ifelse(grepl("^retain_", effect$target), "Interface", "Random")
if (nrow(effect) > 0) {
  p <- ggplot(effect, aes(width, attenuation, colour = removal, group = removal)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_line() + geom_point(size = 2) +
    facet_grid(gene ~ domain, labeller = label_wrap_gen(20)) +
    labs(x = "Interface width (micrometers)", y = "Whole-cell effect minus retained effect",
      colour = "Bins removed") +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(out, "candidate_removal_attenuation.png"), p, width = 8.5, height = 4.5, dpi = 300)
}
