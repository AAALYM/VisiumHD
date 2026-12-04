# Plot paired face differences using the same anchors in every distance band.
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
root <- args[[1]]
out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
paired <- read.csv(file.path(root, "paired_bands", "mixture_formula_comparison.csv"))
paired$section_band <- interaction(paired$section_id, paired$domain, paired$state)
paired$distance_um <- factor(paired$band, levels = 0:2, labels = c("0-2", "2-4", "4-6"))
write.csv(paired, file.path(out, "paired_band_effects.csv"), row.names = FALSE)

# End each trajectory at the last observed band and keep the weightings separate.
p <- ggplot(paired, aes(distance_um, delta_alpha, group = section_band, colour = section_id)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(alpha = .6) + geom_point(size = 1.4) +
  facet_grid(weighting ~ domain, labeller = label_wrap_gen(18)) +
  labs(x = "Distance from interface (micrometers)", y = "Difference in fitted donor fraction", colour = "Section") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(out, "paired_interface_distance.png"), p, width = 13, height = 5, dpi = 300)

# Show original model coefficients and their Wald confidence intervals.
candidates <- read.csv(file.path(root, "libraries", "candidate_gene_audit.csv"))
candidates <- subset(candidates, gene %in% c("FCGBP", "CD74") & min_cells == 30 &
  scope == "common" & target == "retain_mye_2")
candidates$compartment <- factor(candidates$compartment,
  levels = c("nuclear", "retain_mye_2", "whole"),
  labels = c("Nucleus", "Myeloid interface removed", "Whole cell"))
if (nrow(candidates) > 0) {
  p <- ggplot(candidates, aes(log2FoldChange, compartment)) +
    geom_vline(xintercept = 0, colour = "grey55") +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = .16, orientation = "y") +
    geom_point(colour = "#226B8C", size = 2.5) +
    facet_grid(gene ~ domain, labeller = label_wrap_gen(20)) +
    labs(x = "Contact effect, log2 fold change (95% Wald CI)", y = NULL) +
    theme_bw(base_size = 11)
  ggsave(file.path(out, "candidate_compartment_effects.png"), p, width = 9, height = 4, dpi = 300)
}
