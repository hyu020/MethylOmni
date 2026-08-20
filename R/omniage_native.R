.omniage_resource_path <- function(name, omniage_dir = getOption("MethylOmni.omniage_dir")) {
  if (!is.null(omniage_dir)) {
    path <- file.path(omniage_dir, name)
    if (file.exists(path)) return(path)
  }
  if (requireNamespace("MethylOmniData", quietly = TRUE)) {
    path <- MethylOmniData::omniage_resource_path(name)
    if (nzchar(path) && file.exists(path)) return(path)
  }
  stop("OmniAge-derived model resource unavailable: ", name, call. = FALSE)
}

.load_omniage_resource <- function(name) .cached_rds(.omniage_resource_path(name))

.omniage_required_probes <- function(info) {
  engine <- info$engine[[1L]]
  asset <- .load_omniage_resource(info$resource_file[[1L]])
  if (engine == "epitoc3") return(rownames(asset))
  if (engine %in% c("stemtoc", "stemtoc_vitro", "hypoclock")) return(as.character(asset))
  if (engine %in% c("epicmit_hyper", "epicmit_hypo")) {
    pattern <- if (engine == "epicmit_hyper") "hyper" else "hypo"
    return(as.character(asset[grep(pattern, asset$epiCMIT.class, ignore.case = TRUE), 1L]))
  }
  if (engine == "cortical_clock") {
    coef <- asset$CorticalClock_coef
    return(as.character(coef[-1L, 1L]))
  }
  if (engine == "bernabeu_cage") {
    return(unique(c(
      sub("_2$", "", rownames(asset$Bernabeu_cAge_coef)),
      sub("_2$", "", rownames(asset$Bernabeu_cAge_coef_log))
    )))
  }
  if (engine == "dnam_fitage") {
    grim_required <- unique(as.character(
      .load_rdata_resource("mage_ref.RData")$GrimAge_CpG
    ))
    return(unique(c(as.character(asset$AllCpGs), grim_required)))
  }
  stop("Unknown OmniAge-derived engine: ", engine, call. = FALSE)
}

.simple_site_score <- function(betaM, info, required, fun, missing_policy) {
  qc <- .complex_qc(betaM, info$clock_id, required, info$min_coverage,
                    info$hard_coverage_gate, missing_policy,
                    rescue_status = "QC_PRESENT_ONLY")
  present <- intersect(required, rownames(betaM))
  value <- rep(NA_real_, ncol(betaM)); names(value) <- colnames(betaM)
  allowed <- .qc_allowed(qc, "QC_PRESENT_ONLY")
  if (length(present) && any(allowed)) {
    value[allowed] <- fun(betaM[present, allowed, drop = FALSE])
  }
  list(value = value, raw = value, qc = qc, auxiliary = data.frame())
}

.score_epitoc3 <- function(betaM, info, chronAge, missing_policy) {
  params <- .load_omniage_resource(info$resource_file[[1L]])
  required <- rownames(params)
  qc <- .complex_qc(betaM, info$clock_id, required, info$min_coverage,
                    info$hard_coverage_gate, missing_policy,
                    rescue_status = "QC_PRESENT_ONLY")
  present <- intersect(required, rownames(betaM))
  x <- betaM[present, , drop = FALSE]
  p <- params[present, , drop = FALSE]
  delta <- as.numeric(p[, 1L]); beta0 <- as.numeric(p[, 2L])
  tnsc <- colMeans(sweep(x, 1L, beta0, "-") * (2 / (delta * (1 - beta0))), na.rm = TRUE)
  tnsc2 <- colMeans(x * (2 / delta), na.rm = TRUE)
  aux <- data.frame(sample_id = colnames(betaM), TNSC = tnsc, TNSC2 = tnsc2,
                    avEpiTOC3 = colMeans(x, na.rm = TRUE), stringsAsFactors = FALSE)
  if (!is.null(chronAge)) {
    aux$irS <- tnsc / chronAge
    aux$irS2 <- tnsc2 / chronAge
  }
  allowed <- .qc_allowed(qc, "QC_PRESENT_ONLY")
  tnsc[!allowed] <- NA_real_
  aux[!allowed, setdiff(names(aux), "sample_id")] <- NA_real_
  list(value = tnsc, raw = tnsc, qc = qc, auxiliary = aux)
}

.score_cortical <- function(betaM, info, missing_policy) {
  asset <- .load_omniage_resource(info$resource_file[[1L]])
  coef <- asset$CorticalClock_coef
  required <- as.character(coef[-1L, 1L])
  qc <- .complex_qc(betaM, info$clock_id, required, info$min_coverage,
                    info$hard_coverage_gate, missing_policy,
                    rescue_status = "QC_REFERENCE_IMPUTED")
  ref <- as.numeric(asset$CorticalClock_ref); names(ref) <- names(asset$CorticalClock_ref)
  x <- .reference_complete(betaM, required, ref, qc)
  w <- as.numeric(coef[-1L, 2L]); names(w) <- required
  raw <- as.numeric(as.numeric(coef[1L, 2L]) + crossprod(x, w))
  value <- .anti_trafo(raw); names(value) <- names(raw) <- colnames(betaM)
  list(value = value, raw = raw, qc = qc, auxiliary = data.frame())
}

.score_bernabeu <- function(betaM, info, missing_policy) {
  asset <- .load_omniage_resource(info$resource_file[[1L]])
  required <- .omniage_required_probes(info)
  qc <- .complex_qc(betaM, info$clock_id, required, info$min_coverage,
                    info$hard_coverage_gate, missing_policy,
                    rescue_status = "QC_REFERENCE_IMPUTED")
  ref <- setNames(as.numeric(asset$Bernabeu_cAge_means$mean),
                  rownames(asset$Bernabeu_cAge_means))
  x <- .reference_complete(betaM, required, ref, qc)
  # Match OmniAge: random sample-level NA is replaced by the probe mean.
  for (i in seq_len(nrow(x))) {
    miss <- !is.finite(x[i, ])
    if (any(miss)) x[i, miss] <- ref[[rownames(x)[i]]]
  }
  square_names <- unique(c(
    grep("_2$", rownames(asset$Bernabeu_cAge_coef), value = TRUE),
    grep("_2$", rownames(asset$Bernabeu_cAge_coef_log), value = TRUE)
  ))
  base_names <- sub("_2$", "", square_names)
  x2 <- x[base_names, , drop = FALSE]^2
  rownames(x2) <- square_names
  features <- rbind(x, x2)
  predict_one <- function(coef, intercept) {
    w <- as.numeric(coef[, 1L]); names(w) <- rownames(coef)
    as.numeric(intercept + crossprod(features[names(w), , drop = FALSE], w))
  }
  value <- predict_one(asset$Bernabeu_cAge_coef, asset$Bernabeu_cAge_intercept)
  under20 <- is.finite(value) & value < 20
  if (any(under20)) {
    w <- as.numeric(asset$Bernabeu_cAge_coef_log[, 1L])
    names(w) <- rownames(asset$Bernabeu_cAge_coef_log)
    value[under20] <- exp(as.numeric(asset$Bernabeu_cAge_intercept_log +
      crossprod(features[names(w), under20, drop = FALSE], w)))
  }
  names(value) <- colnames(betaM)
  raw <- value
  list(value = value, raw = raw, qc = qc, auxiliary = data.frame())
}

.score_dnam_fitage <- function(betaM, info, chronAge, sexVec, missing_policy) {
  asset <- .load_omniage_resource(info$resource_file[[1L]])
  fit_required <- as.character(asset$AllCpGs)
  required <- .omniage_required_probes(info)
  qc <- .complex_qc(betaM, info$clock_id, required, info$min_coverage,
                    info$hard_coverage_gate, missing_policy,
                    rescue_status = "QC_REFERENCE_IMPUTED")
  empty <- setNames(rep(NA_real_, ncol(betaM)), colnames(betaM))
  if (is.null(chronAge) || is.null(sexVec)) {
    qc$status[] <- "MISSING_AGE_OR_SEX"
    return(list(value = empty, raw = empty, qc = qc, auxiliary = data.frame()))
  }
  female <- sexVec == "Female"
  x <- matrix(NA_real_, nrow = ncol(betaM), ncol = length(fit_required),
              dimnames = list(colnames(betaM), fit_required))
  present <- intersect(fit_required, rownames(betaM))
  x[, present] <- t(betaM[present, , drop = FALSE])
  for (j in seq_along(fit_required)) {
    miss <- !is.finite(x[, j])
    if (any(miss & female)) x[miss & female, j] <- asset$Female_Medians_All[[fit_required[[j]]]][1]
    if (any(miss & !female)) x[miss & !female, j] <- asset$Male_Medians_All[[fit_required[[j]]]][1]
  }
  df <- data.frame(SampleID = colnames(betaM), Female = as.numeric(female),
                   Age = as.numeric(chronAge), x, check.names = FALSE)
  apply_model <- function(mod, rows = seq_len(nrow(df))) {
    vars <- as.character(mod$term[-1L])
    as.numeric(mod$estimate[1L] + as.matrix(df[rows, vars, drop = FALSE]) %*%
                 as.numeric(mod$estimate[-1L]))
  }
  aux <- data.frame(sample_id = colnames(betaM), Female = as.numeric(female),
                    Age = as.numeric(chronAge), stringsAsFactors = FALSE)
  aux$DNAmVO2max <- apply_model(asset$VO2maxModel)
  pairs <- list(
    DNAmGait_noAge = c("Gait_noAge_Females", "Gait_noAge_Males"),
    DNAmGrip_noAge = c("Grip_noAge_Females", "Grip_noAge_Males"),
    DNAmGait_wAge = c("Gait_wAge_Females", "Gait_wAge_Males"),
    DNAmGrip_wAge = c("Grip_wAge_Females", "Grip_wAge_Males"),
    DNAmFEV1_wAge = c("FEV1_wAge_Females", "FEV1_wAge_Males")
  )
  for (nm in names(pairs)) {
    val <- rep(NA_real_, nrow(df))
    fi <- which(female); mi <- which(!female)
    if (length(fi)) val[fi] <- apply_model(asset[[pairs[[nm]][1L]]], fi)
    if (length(mi)) val[mi] <- apply_model(asset[[pairs[[nm]][2L]]], mi)
    aux[[nm]] <- val
  }
  grim <- .score_grim(betaM, "GrimAgeV1", chronAge, sexVec, missing_policy)
  aux$DNAmGrimAge <- grim$value
  value <- empty
  allowed <- .qc_allowed(qc, "QC_REFERENCE_IMPUTED") &
    .qc_allowed(grim$qc, "QC_REFERENCE_IMPUTED")
  fi <- which(female & allowed & is.finite(aux$DNAmGrimAge))
  if (length(fi)) {
    d <- aux[fi, ]
    value[fi] <- 0.1044232 * ((d$DNAmVO2max - 46.825091) / -0.13620215) +
      0.1742083 * ((d$DNAmGrip_noAge - 39.857718) / -0.22074456) +
      0.2278776 * ((d$DNAmGait_noAge - 2.508547) / -0.01245682) +
      0.4934908 * ((d$DNAmGrimAge - 7.978487) / 0.80928530)
  }
  mi <- which(!female & allowed & is.finite(aux$DNAmGrimAge))
  if (length(mi)) {
    d <- aux[mi, ]
    value[mi] <- 0.1390346 * ((d$DNAmVO2max - 49.836389) / -0.141862925) +
      0.1787371 * ((d$DNAmGrip_noAge - 57.514016) / -0.253179827) +
      0.1593873 * ((d$DNAmGait_noAge - 2.349080) / -0.009380061) +
      0.5228411 * ((d$DNAmGrimAge - 9.549733) / 0.835120557)
  }
  dependency_fail <- !.qc_allowed(grim$qc, "QC_REFERENCE_IMPUTED") |
    !is.finite(grim$value)
  qc$status[dependency_fail] <- "DEPENDENCY_GRIMAGE_FAIL"
  aux$DNAmFitAge <- unname(value)
  list(value = value, raw = value, qc = qc, auxiliary = aux)
}

.score_omniage_native <- function(betaM, info, chronAge, sexVec, missing_policy) {
  engine <- info$engine[[1L]]
  if (engine == "epitoc3") return(.score_epitoc3(betaM, info, chronAge, missing_policy))
  if (engine == "cortical_clock") return(.score_cortical(betaM, info, missing_policy))
  if (engine == "bernabeu_cage") return(.score_bernabeu(betaM, info, missing_policy))
  if (engine == "dnam_fitage") return(.score_dnam_fitage(betaM, info, chronAge, sexVec, missing_policy))
  required <- .omniage_required_probes(info)
  if (engine %in% c("stemtoc", "stemtoc_vitro")) {
    return(.simple_site_score(betaM, info, required,
      function(x) apply(x, 2L, stats::quantile, probs = 0.95, na.rm = TRUE), missing_policy))
  }
  if (engine == "hypoclock") {
    return(.simple_site_score(betaM, info, required,
      function(x) 1 - colMeans(x, na.rm = TRUE), missing_policy))
  }
  if (engine == "epicmit_hyper") {
    return(.simple_site_score(betaM, info, required,
      function(x) colMeans(x, na.rm = TRUE), missing_policy))
  }
  if (engine == "epicmit_hypo") {
    return(.simple_site_score(betaM, info, required,
      function(x) 1 - colMeans(x, na.rm = TRUE), missing_policy))
  }
  stop("Unknown OmniAge-derived engine: ", engine, call. = FALSE)
}
