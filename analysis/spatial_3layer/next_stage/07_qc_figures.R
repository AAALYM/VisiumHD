# Three descriptive QC figures from release-safe aggregate CSV files.
library(ggplot2)
out <- commandArgs(trailingOnly = TRUE)[1]
read <- function(name) read.csv(file.path(out, name))
write <- function(plot, name) {
  path <- file.path(out, name)
  if (file.exists(path)) stop("existing figure output")
  ggsave(path, plot, width = 9, height = 5, dpi = 300)
}

# The same six section IDs are used as display labels in each panel.
dom <- read("domain_counts.csv")
domain_colors <- c(D1_HypoxicCore = "#C0292B", D6_FibroticECM = "#E67E22",
  D2_Perivascular_MVP = "#F1C40F", D3_ReactiveIFN = "#7D3C98",
  D4_ProliferativeCore = "#1E8449", D5_InfiltrativeEdge = "#2E86C1", Unassigned_A = "#D5D8DC")
write(ggplot(dom, aes(section_id, n_cells, fill = domain)) +
  geom_col(position = "fill") + scale_y_continuous(labels = scales::label_percent()) +
  scale_fill_manual(values = domain_colors) +
  labs(x = "Section", y = "Share of cells", fill = "Route A domain") +
  theme_minimal(), "domain_composition.png")

# Only paired independent patients count toward the README feasibility gate.
bulk <- read("pseudobulk_pair_coverage.csv")
counts <- as.data.frame(table(Layer = bulk$layer, Gate = bulk$min_cells,
                              Paired_patients = bulk$n_paired_patients))
write(ggplot(counts, aes(Paired_patients, Freq, fill = Gate)) +
  geom_col(position = "dodge") + facet_wrap(~Layer, scales = "free_y") +
  labs(x = "Paired independent patients", y = "Number of comparisons", fill = "Cells per group") +
  theme_minimal(), "pseudobulk_coverage.png")

# RNA support requires a nonzero UMI sum on both faces of the same anchor.
bins <- subset(read("interface_paired_support.csv"), scope == "section")
write(ggplot(bins, aes(section_id, paired_anchors)) +
  geom_col(fill = "grey82") +
  geom_col(aes(y = paired_anchors_with_umi_both_faces), fill = "#0072B2") +
  labs(x = "Section", y = "Paired malignant anchors",
       caption = "Blue indicates UMI detected on both faces") +
  theme_minimal(), "interface_coverage.png")
