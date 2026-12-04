# Separate total myeloid exposure from proliferative composition in each section.
suppressPackageStartupMessages({library(arrow); library(sandwich)})
args <- commandArgs(trailingOnly = TRUE)
data <- read_parquet(args[[1]])
out <- args[[2]]
data$log_umi <- log1p(data$mal_nUMI)
data$log_area <- log1p(data$area_um2)
data$mye_proliferative_share <- with(data, ifelse(mye_neighbor_fraction > 0,
  neighbor_Proliferation / mye_neighbor_fraction, NA_real_))
response <- "mal_mp_z_UCell_Proliferation"
controls <- c("log_umi", "log_area", "local_density", "n_neighbors",
  "same_domain_noncontact_mye_fraction")
predictors <- c("mye_neighbor_fraction", "mye_proliferative_share")
domains <- c("D4_ProliferativeCore", "D6_FibroticECM")
rows <- list()
qc <- list()

# Standardize numerical covariates within each fitted section.
for (section in unique(data$section_id)) for (kind in c("total", "composition")) {
  original <- subset(data, section_id == section & domain %in% domains)
  exposure <- if (kind == "total") predictors[1] else predictors
  for (adjustment in c("base", "state")) {
    fields <- c(exposure, controls, "domain", if (adjustment == "state") "state_fine")
    x <- original[complete.cases(original[, c(fields, response, "x_um", "y_um")]), ]
    if (!nrow(x)) next
    fields <- fields[vapply(x[fields], function(v) length(unique(v)) > 1L, logical(1))]
    if (!all(exposure %in% fields) || nrow(x) <= length(fields)) next
    overlap <- vapply(controls, function(field) {
      a <- x[x$contact_group == "Mal_only", field, drop = TRUE]
      b <- x[x$contact_group == "Mye_high", field, drop = TRUE]
      if (!length(a) || !length(b)) return(NA_real_)
      width <- diff(range(c(a, b)))
      if (width == 0) return(1)
      max(0, min(max(a), max(b)) - max(min(a), min(b))) / width
    }, numeric(1))
    numeric_fields <- fields[vapply(x[fields], is.numeric, logical(1))]
    x[numeric_fields] <- lapply(x[numeric_fields], function(v) as.numeric(scale(v)))
    model <- lm(reformulate(fields, response), x)
    matrix <- model.matrix(model)
    if (model$df.residual <= 0L) next
    nearest <- RANN::nn2(x[, c("x_um", "y_um")], k = 2)$nn.idx[, 2]
    rho <- suppressWarnings(cor(residuals(model), residuals(model)[nearest]))
    # Reuse the frozen 50-micrometer spatial radius and its diameter for clustering.
    for (width in c(50, 100)) {
      block <- interaction(floor(x$x_um / width), floor(x$y_um / width), drop = TRUE)
      qc[[length(qc) + 1L]] <- data.frame(section_id = section, model = kind, adjustment,
        width_um = width, n_available = nrow(original), n_fitted = nrow(x),
        blocks = nlevels(block), condition_number = kappa(matrix, exact = TRUE),
        rank = model$rank, terms = ncol(matrix), residual_nearest_rho = rho,
        low_exposure = min(original$mye_neighbor_fraction, na.rm = TRUE),
        high_exposure = max(original$mye_neighbor_fraction, na.rm = TRUE),
        n_malignant_only = sum(x$contact_group == "Mal_only"),
        n_myeloid_high = sum(x$contact_group == "Mye_high"),
        as.list(setNames(overlap, paste0("overlap_", names(overlap)))))
      if (nlevels(block) <= 1L) next
      v <- tryCatch(vcovCL(model, cluster = block, type = "HC1"), error = function(e) NULL)
      if (is.null(v)) next
      estimated <- intersect(exposure, rownames(v))
      if (!length(estimated)) next
      beta <- coef(model)[estimated]
      se <- sqrt(pmax(diag(v)[estimated], 0))
      crit <- qt(.975, df = nlevels(block) - 1L)
      rows[[length(rows) + 1L]] <- data.frame(section_id = section, model = kind, adjustment,
        width_um = width, exposure = estimated, beta, se, ci_low = beta - crit * se,
        ci_high = beta + crit * se)
    }
  }
}
write.csv(do.call(rbind, rows), file.path(out, "continuous_contact_effects.csv"), row.names = FALSE)
write.csv(do.call(rbind, qc), file.path(out, "continuous_contact_diagnostics.csv"), row.names = FALSE)
