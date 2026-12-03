# ==============================================================================
# PPT Part 1 - Layer 1: 6 classic domains + concentric gradient
# 依赖: arrow dplyr tidyr ggplot2 ggrastr patchwork png jsonlite scales viridis
# 运行: analysis\spatial_3layer\run_r_seurat6.bat plot_part1_ppt_figures.R
#
# 与最初草稿的差别（全部按盘上实况）
#   1. 列名: routeA_domain / core_edge_axis01 / d_hypoxia_um（不是 domain_v3）
#   2. 场列名: fld_Malignant__Hypoxia 等（双下划线，不是 fld_mal_Hypoxia_Stress）
#   3. H&E 与 scalefactors 在 _work/ 下，文件名是 {sample}_square_002um_scalefactors_json.json
#   4. layer1_domains_v3.parquet 已含坐标与谱系，无需再 join layer0
#   5. 平滑曲线改为对 50 µm 分箱均值画 LOESS（原写法对 74k 细胞逐点平滑太慢）
# ==============================================================================
suppressPackageStartupMessages({
  library(arrow); library(dplyr); library(tidyr); library(ggplot2)
  library(ggrastr); library(patchwork); library(png); library(jsonlite)
  library(scales); library(viridis)
})

OUT_DIR <- "C:/VisiumHD/analysis/spatial_3layer/outputs/ppt_part1_50um"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT <- "C:/VisiumHD/analysis/spatial_3layer/outputs"
WORK <- "C:/VisiumHD/analysis/spatial_3layer/_work"

COL_DOM  <- "routeA_domain"
COL_AXIS <- "core_edge_axis01"
COL_DHYP <- "d_hypoxia_um"

df <- read_parquet(file.path(OUT, "layer1_domains_v3_50um.parquet"))

ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  s <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2))
  sb <- sum(choose(colSums(tab), 2))
  expd <- sa * sb / choose(n, 2); mx <- (sa + sb) / 2
  (s - expd) / (mx - expd)
}

domain_levels <- c("D1_HypoxicCore", "D6_FibroticECM", "D2_Perivascular_MVP",
                   "D3_ReactiveIFN", "D4_ProliferativeCore", "D5_InfiltrativeEdge",
                   "Baseline_Unpolarized")
df <- df %>% mutate(
  dom_clean = case_when(
    grepl("D1|Hypox", .data[[COL_DOM]], ignore.case = TRUE)      ~ "D1_HypoxicCore",
    grepl("D6|Fibro|ECM", .data[[COL_DOM]], ignore.case = TRUE)  ~ "D6_FibroticECM",
    grepl("D2|Peri|MVP", .data[[COL_DOM]], ignore.case = TRUE)   ~ "D2_Perivascular_MVP",
    grepl("D3|IFN", .data[[COL_DOM]], ignore.case = TRUE)        ~ "D3_ReactiveIFN",
    grepl("D4|Prolif", .data[[COL_DOM]], ignore.case = TRUE)     ~ "D4_ProliferativeCore",
    grepl("D5|Edge|Infil", .data[[COL_DOM]], ignore.case = TRUE) ~ "D5_InfiltrativeEdge",
    TRUE                                                         ~ "Baseline_Unpolarized"),
  dom_clean = factor(dom_clean, levels = domain_levels))

DOMAIN_PAL <- c(
  D1_HypoxicCore = "#C0292B", D6_FibroticECM = "#E67E22",
  D2_Perivascular_MVP = "#F1C40F", D3_ReactiveIFN = "#7D3C98",
  D4_ProliferativeCore = "#1E8449", D5_InfiltrativeEdge = "#2E86C1",
  Baseline_Unpolarized = "#D5D8DC")

DOMAIN_LABELS <- c(
  D1_HypoxicCore = "D1 Hypoxic Core", D6_FibroticECM = "D6 Fibrotic / ECM Rim",
  D2_Perivascular_MVP = "D2 Perivascular / MVP", D3_ReactiveIFN = "D3 Reactive IFN",
  D4_ProliferativeCore = "D4 Proliferative Core", D5_InfiltrativeEdge = "D5 Infiltrative Edge",
  Baseline_Unpolarized = "Baseline / Unpolarized")

HE_PATHS <- list(
  `1_merged` = list(img = file.path(WORK, "1_merged_tissue_lowres_image.png"),
                    sf  = file.path(WORK, "1_merged_square_002um_scalefactors_json.json")),
  `2_merged` = list(img = file.path(WORK, "2_merged_tissue_lowres_image.png"),
                    sf  = file.path(WORK, "2_merged_square_002um_scalefactors_json.json")))

load_faded_he_crop <- function(sample_id, sub_df, he_alpha = 0.35, pad_um = 150) {
  hp <- HE_PATHS[[sample_id]]
  img <- readPNG(hp$img); sf <- fromJSON(hp$sf)
  upp <- sf$microns_per_pixel / sf$tissue_lowres_scalef
  c0 <- max(1L, floor((min(sub_df$x_um) - pad_um) / upp) + 1L)
  c1 <- min(ncol(img), ceiling((max(sub_df$x_um) + pad_um) / upp) + 1L)
  r0 <- max(1L, floor((min(sub_df$y_um) - pad_um) / upp) + 1L)
  r1 <- min(nrow(img), ceiling((max(sub_df$y_um) + pad_um) / upp) + 1L)
  crop <- img[r0:r1, c0:c1, 1:3, drop = FALSE]
  list(raster = pmin(pmax(crop * he_alpha + (1 - he_alpha), 0), 1),
       xmin = (c0 - 1) * upp, xmax = c1 * upp,
       ymin_um = (r0 - 1) * upp, ymax_um = r1 * upp)
}

add_scalebar <- function(he, bar_um = 500) {
  x0 <- he$xmin + (he$xmax - he$xmin) * 0.05
  y0 <- -he$ymax_um + (he$ymax_um - he$ymin_um) * 0.07
  list(annotate("segment", x = x0, xend = x0 + bar_um, y = y0, yend = y0,
                colour = "#111111", linewidth = 0.9),
       annotate("text", x = x0 + bar_um / 2, y = y0 + (he$ymax_um - he$ymin_um) * 0.045,
                label = paste0(bar_um, " um"), size = 2.4, fontface = "bold",
                colour = "#111111"))
}

theme_ppt_spatial <- function() {
  theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 11.5,
                                    margin = margin(b = 3)),
          legend.title = element_text(face = "bold", size = 9),
          legend.text = element_text(size = 8),
          plot.margin = margin(3, 3, 3, 3))
}

draw_domains <- function(sub, he, title) {
  ggplot() +
    annotation_raster(he$raster, xmin = he$xmin, xmax = he$xmax,
                      ymin = -he$ymax_um, ymax = -he$ymin_um, interpolate = TRUE) +
    geom_point_rast(data = sub %>% filter(dom_clean == "Baseline_Unpolarized"),
                    aes(x_um, -y_um, colour = dom_clean), size = 0.12, alpha = 0.28,
                    raster.dpi = 300) +
    geom_point_rast(data = sub %>% filter(dom_clean != "Baseline_Unpolarized") %>%
                      arrange(dom_clean),
                    aes(x_um, -y_um, colour = dom_clean), size = 0.16, alpha = 0.85,
                    raster.dpi = 300) +
    add_scalebar(he, 500) +
    coord_fixed(xlim = c(he$xmin, he$xmax), ylim = c(-he$ymax_um, -he$ymin_um),
                expand = FALSE) +
    scale_colour_manual(values = DOMAIN_PAL, labels = DOMAIN_LABELS, drop = FALSE,
                        name = "Layer 1 Spatial Domain",
                        guide = guide_legend(nrow = 2, override.aes = list(size = 3.2, alpha = 1))) +
    labs(title = title) + theme_ppt_spatial()
}

# ==============================================================================
# Fig 1: domain agreement, section balance and ambient RNA flag
# Entropy uses natural logarithms, normalized to the maximum across the observed sections.
# The flag rate uses all cells in the domain as the denominator.
audit <- df %>%
  count(dom_clean, section_id) %>%
  group_by(dom_clean) %>%
  summarise(entropy = -sum((n / sum(n)) * log(n / sum(n))) /
              log(n_distinct(df$section_id)), .groups = "drop") %>%
  left_join(df %>% group_by(dom_clean) %>%
              summarise(ambient = sum(mal_is_ambient_astro_flagged %in% TRUE) / n(),
                        .groups = "drop"), by = "dom_clean")

audit_panel <- function(metric, title, label) {
  ggplot(audit, aes(.data[[metric]], dom_clean, fill = dom_clean)) +
    geom_col(show.legend = FALSE) +
    scale_fill_manual(values = DOMAIN_PAL) +
    scale_y_discrete(limits = rev(domain_levels), labels = DOMAIN_LABELS) +
    scale_x_continuous(labels = label) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
}
p_entropy <- audit_panel("entropy", "B  Section distribution entropy", label_number())
p_ambient <- audit_panel("ambient", "C  Ambient astrocyte RNA flag", label_percent())

cm <- df %>% filter(!is.na(routeB_domain)) %>%
  count(dom_clean, routeB_domain) %>% group_by(dom_clean) %>%
  mutate(prop = n / sum(n)) %>% ungroup()
pB <- ggplot(cm, aes(routeB_domain, dom_clean, fill = prop)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(prop >= 0.05, sprintf("%.2f", prop), "")),
            size = 2.3, colour = ifelse(cm$prop > 0.55, "white", "black")) +
  scale_fill_gradient(low = "white", high = "#2b8cbe", limits = c(0, 1),
                      name = "row fraction") +
  scale_y_discrete(limits = rev(domain_levels), labels = DOMAIN_LABELS) +
  labs(title = sprintf("A  Anchored domains vs clusters (ARI = %.3f)",
                       ari(df$routeA_domain, df$routeB_domain)),
       subtitle = "Historical lineage-only 50 um reference ARI: 0.182",
       x = "Mini-batch k-means cluster", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        panel.grid = element_blank(), axis.text.x = element_text(size = 8))

fig1 <- (pB | (p_entropy / p_ambient)) + plot_layout(widths = c(1.25, 1)) +
  plot_annotation(title = "Layer 1 | Agreement and domain composition",
                  theme = theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5)))
ggsave(file.path(OUT_DIR, "PPT_Fig1_Method_Validation.png"), fig1,
       width = 13.5, height = 6.4, dpi = 300)

# ==============================================================================
# Fig 2 (Slide 2): six sections x six domains on H&E + composition
# ==============================================================================
sec_order <- c("2A", "1A", "1B", "2B", "2C", "1C")  # Section layout from the attachment
plot_one_sec_domain <- function(sec) {
  sub <- df %>% filter(section_id == sec)
  he <- load_faded_he_crop(unique(sub$sample_id)[1], sub)
  draw_domains(sub, he, sprintf("Section %s (n = %s)", sec, comma(nrow(sub)))) +
    theme(legend.position = "none")
}
p_6sec <- wrap_plots(lapply(sec_order, plot_one_sec_domain), ncol = 3)

p_comp <- df %>% mutate(section_id = factor(section_id, levels = rev(sec_order))) %>%
  count(section_id, dom_clean) %>% group_by(section_id) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(prop, section_id, fill = dom_clean)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.25) +
  scale_x_continuous(labels = percent_format(), expand = c(0, 0)) +
  scale_fill_manual(values = DOMAIN_PAL, guide = "none") +
  labs(title = "Domain composition", x = "proportion of cells", y = NULL) +
  theme_minimal(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(face = "bold", size = 9))

legend_bar <- ggplot(data.frame(dom_clean = factor(domain_levels, levels = domain_levels)),
                     aes(1, 1, colour = dom_clean)) +
  geom_point(size = 0, alpha = 0) +
  scale_colour_manual(values = DOMAIN_PAL, labels = DOMAIN_LABELS, drop = FALSE,
                      name = "Layer 1 Spatial Domain",
                      guide = guide_legend(nrow = 1,
                                           override.aes = list(size = 3.4, alpha = 1))) +
  theme_void(base_size = 9) +
  theme(legend.position = "bottom",
        legend.title = element_text(face = "bold", size = 9),
        legend.text = element_text(size = 8))

fig2 <- ((p_6sec | p_comp) + plot_layout(widths = c(3.4, 1.15))) / legend_bar +
  plot_layout(heights = c(1, 0.055)) +
  plot_annotation(
    title = "Layer 1 macro spatial domains across six GBM sections",
    caption = paste("50 um uniform neighbourhood, self and strict-edge contacts removed;",
                    "gate: max composite score >= 0.5, otherwise Baseline."),
    theme = theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
                  plot.caption = element_text(size = 7, colour = "grey35")))
ggsave(file.path(OUT_DIR, "PPT_Fig2_6Sec_SixDomains_on_HE.png"), fig2,
       width = 15, height = 8.6, dpi = 300)

# ==============================================================================
# Fig 3 (Slide 3): 2A concentric triptych
# ==============================================================================
sec_2a <- df %>% filter(section_id == "2A")
he_2a <- load_faded_he_crop("2_merged", sec_2a, pad_um = 80)

p3_a <- draw_domains(sec_2a, he_2a, "A. 2A domains (D1 core + D6 rim)") +
  theme(legend.position = "none")

sec_2a_ring <- sec_2a %>%
  mutate(d_cap = pmin(.data[[COL_DHYP]], 1200),
         is_ring = (!is.na(.data[[COL_DHYP]])) &
           (abs(.data[[COL_DHYP]] - 100) <= 6 | abs(.data[[COL_DHYP]] - 250) <= 6 |
              abs(.data[[COL_DHYP]] - 500) <= 6))

p3_b <- ggplot() +
  annotation_raster(he_2a$raster, xmin = he_2a$xmin, xmax = he_2a$xmax,
                    ymin = -he_2a$ymax_um, ymax = -he_2a$ymin_um, interpolate = TRUE) +
  geom_point_rast(data = sec_2a_ring %>% arrange(desc(d_cap)),
                  aes(x_um, -y_um, colour = d_cap), size = 0.16, alpha = 0.85,
                  raster.dpi = 300) +
  geom_point_rast(data = sec_2a_ring %>% filter(is_ring), aes(x_um, -y_um),
                  colour = "white", size = 0.18, alpha = 0.9, raster.dpi = 300) +
  add_scalebar(he_2a, 500) +
  coord_fixed(xlim = c(he_2a$xmin, he_2a$xmax),
              ylim = c(-he_2a$ymax_um, -he_2a$ymin_um), expand = FALSE) +
  scale_colour_viridis_c(option = "rocket", name = "Distance to nearest\nhypoxic anchor (um)") +
  labs(title = "B. Radial distance field (white rings: 100/250/500 um)") +
  theme_ppt_spatial() + theme(legend.position = "bottom",
                              legend.key.width = unit(1.1, "cm"))

GRAD <- c("Malignant hypoxia" = "fld_Malignant__Hypoxia",
          "Malignant injury" = "fld_Malignant__Injury",
          "Vascular fibroblast" = "fld_Vascular_Stromal__Fibroblast",
          "Pericyte" = "fld_Vascular_Stromal__Pericyte",
          "Myeloid homeostatic MG" = "fld_Myeloid__Homeostatic_microglia",
          "Oligodendrocyte mature OL" = "fld_Oligodendrocyte__Mature_OL",
          "Neuron density" = "dens_Neuron",
          "D5 infiltrative edge" = "D5_InfiltrativeEdge")
GRAD <- GRAD[GRAD %in% colnames(sec_2a)]

gdf <- sec_2a %>% filter(!is.na(.data[[COL_DHYP]]), .data[[COL_DHYP]] <= 1500) %>%
  mutate(dist_bin = floor(.data[[COL_DHYP]] / 50) * 50 + 25) %>%
  select(dist_bin, all_of(unname(GRAD))) %>%
  pivot_longer(-dist_bin, names_to = "col_raw", values_to = "val") %>%
  group_by(col_raw, dist_bin) %>% summarise(m = mean(val, na.rm = TRUE), .groups = "drop") %>%
  group_by(col_raw) %>% mutate(mz = as.numeric(scale(m))) %>% ungroup() %>%
  mutate(feature = names(GRAD)[match(col_raw, unname(GRAD))],
         feature = factor(feature, levels = names(GRAD)))

p3_c <- ggplot(gdf, aes(dist_bin, mz, colour = feature)) +
  geom_vline(xintercept = c(100, 250, 500), linetype = "dashed",
             colour = "grey70", linewidth = 0.4) +
  geom_smooth(method = "loess", span = 0.5, se = FALSE, linewidth = 1.1) +
  scale_colour_manual(values = c("#C0292B", "#E67E22", "#D4AC0D", "#1E8449",
                                 "#2E86C1", "#5B2C6F", "#7F8C8D", "#34495E"),
                      name = NULL) +
  labs(title = "C. Radial profiles (interior peaks: rho = 0.841)",
       x = "distance from hypoxic core (um)", y = "standardised field score (z)") +
  theme_classic(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0),
        legend.position = "bottom", legend.text = element_text(size = 7)) +
  guides(colour = guide_legend(ncol = 3))

fig3 <- (((p3_a | p3_b | p3_c) + plot_layout(widths = c(1.1, 1.1, 1.3))) / legend_bar) +
  plot_layout(heights = c(1, 0.06)) +
  plot_annotation(
    title = "Section 2A | Domain maps and radial profiles",
    caption = "50 um build: hypoxia 25 um, injury/fibrotic 125 um, myeloid proliferation 175 um, pericyte 325 um, homeostatic MG 575 um, mature OL 575 um, neuron/edge 1475 um.",
    theme = theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
                  plot.caption = element_text(size = 7, colour = "grey35")))
ggsave(file.path(OUT_DIR, "PPT_Fig3_2A_Concentric_Rings.png"), fig3,
       width = 15.5, height = 7.4, dpi = 300)

# ==============================================================================
# Fig 4 (Slide 4): cohort-wide Core -> Edge axis
# ==============================================================================
plot_one_sec_axis <- function(sec) {
  sub <- df %>% filter(section_id == sec)
  he <- load_faded_he_crop(unique(sub$sample_id)[1], sub)
  ggplot() +
    annotation_raster(he$raster, xmin = he$xmin, xmax = he$xmax,
                      ymin = -he$ymax_um, ymax = -he$ymin_um, interpolate = TRUE) +
    geom_point_rast(data = sub %>% arrange(.data[[COL_AXIS]]),
                    aes(x_um, -y_um, colour = .data[[COL_AXIS]]),
                    size = 0.15, alpha = 0.85, raster.dpi = 300) +
    add_scalebar(he, 500) +
    coord_fixed(xlim = c(he$xmin, he$xmax), ylim = c(-he$ymax_um, -he$ymin_um),
                expand = FALSE) +
    scale_colour_gradientn(colours = c("#B2182B", "#EF8A62", "#F7F7F7", "#67A9CF", "#2166AC"),
                           limits = c(0, 1), oob = squish, name = "Core -> Edge") +
    labs(title = sprintf("Section %s (median %.2f)", sec,
                         median(sub[[COL_AXIS]], na.rm = TRUE))) +
    theme_ppt_spatial()
}
p4_spatial <- wrap_plots(lapply(sec_order, plot_one_sec_axis), ncol = 3) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

# Sort boxplots by the observed section medians.
axis_order <- df %>% group_by(section_id) %>%
  summarise(axis_median = median(.data[[COL_AXIS]], na.rm = TRUE), .groups = "drop") %>%
  arrange(axis_median) %>% pull(section_id)
p4_box <- df %>% filter(is.finite(.data[[COL_AXIS]])) %>% mutate(section_id = factor(section_id, levels = axis_order)) %>%
  ggplot(aes(section_id, .data[[COL_AXIS]], fill = section_id)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.85) +
  scale_fill_brewer(palette = "RdBu", guide = "none") +
  labs(title = "Section alignment", x = NULL, y = "Core -> Edge axis") +
  theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

p4_dec <- df %>% filter(!is.na(.data[[COL_AXIS]])) %>%
  mutate(decile = factor(ntile(.data[[COL_AXIS]], 10) - 1)) %>%
  count(decile, dom_clean) %>% group_by(decile) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(decile, prop, fill = dom_clean)) +
  geom_col(width = 0.82) +
  scale_y_continuous(labels = percent_format(), expand = c(0, 0)) +
  scale_fill_manual(values = DOMAIN_PAL, guide = "none") +
  labs(title = "Domain shift across deciles", x = "axis decile (0 = core, 9 = edge)",
       y = "proportion") +
  theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

fig4 <- (((p4_spatial | (p4_box / p4_dec)) +
  plot_layout(widths = c(2.6, 1.15))) / legend_bar) +
  plot_layout(heights = c(1, 0.06)) +
  plot_annotation(
    title = "Core-to-edge scores across sections",
    caption = sprintf("Axis scores available for %s of %s cells.",
                      format(sum(is.finite(df[[COL_AXIS]])), big.mark = ","),
                      format(nrow(df), big.mark = ",")),
    theme = theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
                  plot.caption = element_text(size = 7, colour = "grey35")))
ggsave(file.path(OUT_DIR, "PPT_Fig4_6Sec_CoreEdge_Axis.png"), fig4,
       width = 15, height = 8.2, dpi = 300)

cat("\nwritten to", OUT_DIR, ":\n"); print(list.files(OUT_DIR))

# Export the observed section-by-domain breakdown and mean neighbourhood fields.
section_domain <- df %>%
  count(section_id, dom_clean, .drop = FALSE) %>%
  group_by(section_id) %>% mutate(fraction = n / sum(n)) %>% ungroup()
status_fields <- grep("^fld_(Malignant|Myeloid)__", names(df), value = TRUE)
domain_fields <- df %>% group_by(dom_clean) %>%
  summarise(across(all_of(status_fields), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop") %>%
  left_join(audit, by = "dom_clean")
write.csv(section_domain, file.path(OUT_DIR, "section_domain_counts.csv"), row.names = FALSE)
write.csv(domain_fields, file.path(OUT_DIR, "domain_field_means.csv"), row.names = FALSE)
print(section_domain, n = Inf)
print(df %>% summarise(astro_empty = mean(dens_Astrocyte == 0),
                       oligo_empty = mean(dens_Oligodendrocyte == 0)))
cat("ARI Route A vs Route B:", ari(df$routeA_domain, df$routeB_domain), "\n")
