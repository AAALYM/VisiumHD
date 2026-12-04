# Fit patient-specific proliferation score models with spatial cluster-robust uncertainty.
suppressPackageStartupMessages({library(arrow); library(sandwich)})
out <- commandArgs(trailingOnly=TRUE)[1]
d <- read_parquet(file.path(out,"contact_covariates.local.parquet"))
predictors <- c("same_domain_noncontact_mye_fraction","z_fld_Myeloid__Proliferation",
                "z_fld_Myeloid__IFN","z_fld_Myeloid__Hypoxia","mye_neighbor_fraction",
                grep("^neighbor_",names(d),value=TRUE))
d$log_umi <- log1p(d$mal_nUMI)
d$log_area <- log1p(d$area_um2)
response <- "mal_mp_z_UCell_Proliferation"
covariates <- c("domain","log_umi","log_area","local_density","n_neighbors")
rows <- list()
diagnostics <- list()
for (sec in unique(d$section_id)) for (scope in c("D4_D6","All_domains")) {
  original <- d[d$section_id==sec, ]
  if (scope=="D4_D6") original <- original[original$domain %in% c("D4_ProliferativeCore","D6_FibroticECM"), ]
  for (control_state in c(FALSE,TRUE)) {
    vars <- c(predictors,covariates,if(control_state) "state_fine")
    x <- original[complete.cases(original[,c(vars,response)]), ]
    if (!nrow(x)) next
    # A constant predictor within a patient provides no estimable coefficient.
    vars <- vars[vapply(x[vars],function(v) length(unique(v))>1,logical(1))]
    model <- lm(reformulate(vars,response), data=x)
    # Nearest-neighbour residual correlation and overlap of observed covariate ranges.
    nearest <- RANN::nn2(x[,c("x_um","y_um")],k=2)$nn.idx[,2]
    overlap <- vapply(c("log_umi","log_area","local_density","n_neighbors"),function(v) {
      a <- x[x$contact_group=="Mal_only",v,drop=TRUE]
      b <- x[x$contact_group=="Mye_high",v,drop=TRUE]
      if (!length(a) || !length(b)) return(NA_real_)
      denom <- diff(range(c(a,b)))
      if (denom==0) return(1)
      max(0,min(max(a),max(b))-max(min(a),min(b)))/denom
    },numeric(1))
    diagnostics[[length(diagnostics)+1]] <- data.frame(section_id=sec, scope,
      state_adjusted=control_state,n_available=nrow(original),n_complete=nrow(x),
      condition_number=kappa(model,exact=TRUE),
      residual_nearest_neighbor_correlation=cor(residuals(model),residuals(model)[nearest]),
      n_Mal_only=sum(x$contact_group=="Mal_only"),n_Mye_high=sum(x$contact_group=="Mye_high"),
      as.list(overlap))
    # Report HC1 covariance with two block spans anchored to the 50 µm radius and diameter.
    for (width in c(50,100)) {
      blocks <- interaction(floor(x$x_um/width),floor(x$y_um/width),drop=TRUE)
      v <- tryCatch(vcovCL(model, cluster=blocks, type="HC1"),error=function(e) NULL)
      if (is.null(v)) next
      good <- intersect(predictors,rownames(v))
      b <- coef(model)[good]
      se <- sqrt(pmax(diag(v)[good],0))
      rows[[length(rows)+1]] <- data.frame(section_id=sec, scope=scope, state_adjusted=control_state,
        block_um=width, n_complete=nrow(x), n_available=nrow(original), blocks=nlevels(blocks),
        rank=model$rank, terms=ncol(model.matrix(model)), predictor=good, beta=b, se=se,
        ci_low=b-qnorm(.975)*se, ci_high=b+qnorm(.975)*se)
    }
  }
}
write.csv(do.call(rbind,rows),file.path(out,"continuous_contact_effects_audited.csv"),row.names=FALSE)
write.csv(do.call(rbind,diagnostics),file.path(out,"continuous_contact_diagnostics.csv"),row.names=FALSE)
