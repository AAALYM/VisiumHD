# Render the six lineage atlases and comparable marker dot plots.
if (.Platform$OS.type == "windows") Sys.setlocale("LC_CTYPE", ".UTF-8")
suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(ggplot2)
  library(ggrastr)
  library(patchwork)
})
root <- "C:/VisiumHD/analysis/spatial_3layer"
out <- file.path(root, "outputs", "part1_cell_atlas")
sections <- c("2A", "1A", "1B", "2B", "2C", "1C")
lineages <- c("Malignant", "Myeloid", "Vascular_Stromal", "Astrocyte", "Oligodendrocyte", "Neuron")
cells <- read_parquet(file.path(out, "part1_cell_states.parquet"),
                      col_select = c(sample_id, section_id, x_um, y_um, final_lineage, state_fine))

# Functional labels follow the frozen state names. Okabe–Ito provides state colors.
functions <- c(Proliferation = "\u5206\u88c2", IFN_Response = "\u5e72\u6270\u7d20", Hypoxia_Stress = "\u7f3a\u6c27",
  Injury_Reactive = "\u521b\u4f24\u5e94\u6fc0", OPC_like = "\u5c11\u7a81\u524d\u4f53", OPC_AC_Progenitor = "\u80f6\u8d28\u524d\u4f53",
  LA_TAM = "\u8102\u8d28\u5e94\u7b54", Proinflammatory = "\u4fc3\u708e", Hypoxia = "\u7f3a\u6c27", IFN = "\u5e72\u6270\u7d20",
  PVM = "\u8840\u7ba1\u5468", Monocyte = "\u5355\u6838\u6837", Homeostatic_microglia = "\u7a33\u6001\u5c0f\u80f6\u8d28",
  Endothelial_BBB_capillary_like = "\u5c4f\u969c\u5185\u76ae", Endothelial_Arterial_like = "\u52a8\u8109\u5185\u76ae",
  Endothelial_Venous_like = "\u9759\u8109\u5185\u76ae", Pericyte = "\u5468\u7ec6\u80de", vSMC = "\u5e73\u6ed1\u808c",
  Fibroblast_like = "\u57fa\u8d28", Homeostatic_astrocyte_like = "\u7a33\u6001\u661f\u5f62",
  Reactive_astrocyte_like = "\u53cd\u5e94\u661f\u5f62", Mature_OL_like = "\u9ad3\u9798",
  Inhibitory_like = "\u6291\u5236\u6027", Excitatory_like = "\u5174\u594b\u6027", Unresolved = "\u672a\u5b9a\u578b")
palette <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
             "#56B4E9", "#000000", "#F0E442")
font <- "sans"
if (.Platform$OS.type == "windows") {
  windowsFonts(AtlasCJK = windowsFont("Microsoft YaHei"))
  font <- "AtlasCJK"
}
cells$display_state <- ifelse(cells$state_fine %in% setdiff(names(functions), "Unresolved"),
                              cells$state_fine, "Unresolved")

# Calibrate low-resolution histology using the Space Ranger scale factors.
he <- lapply(c("1_merged", "2_merged"), function(sample) {
  p <- file.path(root, "_work", sample)
  img <- png::readPNG(paste0(p, "_tissue_lowres_image.png"))
  sf <- jsonlite::fromJSON(paste0(p, "_square_002um_scalefactors_json.json"))
  list(img = 0.70 + 0.30 * img[, , 1:3], upp = sf$microns_per_pixel / sf$tissue_lowres_scalef)
})
names(he) <- c("1_merged", "2_merged")
spatial_panel <- function(sec, lineage, colors, text) {
  x <- filter(cells, section_id == sec)
  bg <- he[[unique(x$sample_id)]]
  # Crop to the observed tissue and anchor a physical 500 µm scale bar.
  xr <- range(x$x_um)
  yr <- -rev(range(x$y_um))
  xr <- xr + diff(xr) * c(-0.02, 0.02)
  yr <- yr + diff(yr) * c(-0.02, 0.02)
  bx <- xr[1] + 0.04 * diff(xr)
  by <- yr[1] + 0.08 * diff(yr)
  focal <- filter(x, final_lineage == lineage)
  ggplot() +
    annotation_raster(bg$img, 0, dim(bg$img)[2] * bg$upp,
                      -dim(bg$img)[1] * bg$upp, 0) +
    geom_point_rast(data = filter(x, final_lineage != lineage), aes(x_um, -y_um),
                    colour = "#ECECEC", alpha = .15, size = .12, raster.dpi = 300) +
    geom_point_rast(data = filter(focal, display_state == "Unresolved"),
                    aes(x_um, -y_um, colour = display_state),
                    alpha = .35, size = .13, raster.dpi = 300, show.legend = TRUE) +
    geom_point_rast(data = filter(focal, display_state != "Unresolved"),
                    aes(x_um, -y_um, colour = display_state),
                    alpha = .92, size = .19, raster.dpi = 300, show.legend = TRUE) +
    annotate("segment", x = bx, xend = bx + 500, y = by, yend = by, linewidth = .65) +
    annotate("text", x = bx + 250, y = by + .055 * diff(yr), label = "500 um", size = 2.4) +
    coord_fixed(xlim = xr, ylim = yr, expand = FALSE) +
    scale_colour_manual(values = colors, limits = names(colors), labels = text, name = NULL,
                        guide = guide_legend(ncol = 3, override.aes = list(alpha = 1, size = 3))) +
    labs(title = sec) + theme_void(base_family = font) +
    theme(plot.title = element_text(hjust = .5, face = "bold"),
          legend.text = element_text(size = 8))
}

# Freeze state colors, copy-ready labels and cohort counts in one dictionary.
dict <- list()
for (lineage in lineages) {
  n <- cells |> filter(final_lineage == lineage) |> count(display_state)
  states <- setdiff(n$display_state, "Unresolved")
  colors <- c(setNames(palette[seq_along(states)], states), Unresolved = "#BDBDBD")
  n <- n[match(names(colors), n$display_state), ]
  text <- sprintf("%s (%s, %.2f%% | %s)", n$display_state,
                  format(n$n, big.mark = ",", trim = TRUE), 100 * n$n / sum(n$n),
                  functions[n$display_state])
  dict[[lineage]] <- data.frame(lineage, state = n$display_state, n_cells = n$n,
                                 pct = 100*n$n/sum(n$n), color = unname(colors), label = text)
  panels <- lapply(sections, spatial_panel, lineage = lineage, colors = colors, text = text)
  plot <- wrap_plots(panels, ncol = 3, guides = "collect") +
    plot_annotation(title = gsub("_", " / ", lineage))
  plot <- plot & theme(legend.position = "bottom")
  ggsave(file.path(out, paste0("spatial_", lineage, ".png")), plot,
         width = 15, height = 4.5, dpi = 300, bg = "white")
}
write.csv(bind_rows(dict), file.path(out, "part1_state_dictionary.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

# Hold both scales constant across all six lineage panels.
dot <- read.csv(file.path(out, "part1_dotplot.csv"), check.names = FALSE)
markers <- read.csv(file.path(out, "part1_marker_panel.csv"))
dot_panel <- function(lineage) {
  order <- filter(markers, final_lineage == lineage)
  sub <- filter(dot, final_lineage == lineage) |>
    mutate(gene = factor(gene, levels = unique(order$gene)),
           state_label = sprintf("%s (%s)", state_fine, format(n_cells, big.mark = ",", trim = TRUE)))
  labels <- unique(sub$state_label[match(unique(order$anchor_state), sub$state_fine)])
  ggplot(sub, aes(gene, factor(state_label, levels = rev(na.omit(labels))), size = pct.exp,
                  colour = avg.exp.z)) +
    geom_point() + scale_size_area(limits = c(0, 100), max_size = 5, name = "Detected (%)") +
    scale_colour_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                          limits = c(-2, 2), oob = scales::squish, name = "Within-lineage Z") +
    labs(title = lineage, x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, face = "italic"),
          panel.grid.minor = element_blank())
}
plot <- wrap_plots(lapply(lineages[1:2], dot_panel), ncol = 1, guides = "collect") &
  theme(legend.position = "bottom")
ggsave(file.path(out, "dotplot_malignant_myeloid.png"), plot, width = 17, height = 9, dpi = 300)
plot <- wrap_plots(lapply(lineages[3:6], dot_panel), ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")
ggsave(file.path(out, "dotplot_other_lineages.png"), plot, width = 17, height = 8, dpi = 300)
