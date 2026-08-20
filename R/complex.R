.complex_resource_path <- function(name, complex_dir = getOption("MethylOmni.complex_dir")) {
  if (!is.null(complex_dir)) {
    path <- file.path(complex_dir, name)
    if (file.exists(path)) return(path)
  }
  if (requireNamespace("MethylOmniData", quietly = TRUE)) {
    path <- MethylOmniData::complex_resource_path(name)
    if (nzchar(path) && file.exists(path)) return(path)
  }
  stop("Complex model resource unavailable: ", name, call. = FALSE)
}

.methylomni_asset_cache <- new.env(parent = emptyenv())

.cached_rds <- function(path) {
  key <- paste0("rds::", normalizePath(path, winslash = "/", mustWork = TRUE))
  if (!exists(key, envir = .methylomni_asset_cache, inherits = FALSE)) {
    assign(key, readRDS(path), envir = .methylomni_asset_cache)
  }
  get(key, envir = .methylomni_asset_cache, inherits = FALSE)
}

.load_rdata_resource <- function(name) {
  path <- .complex_resource_path(name)
  key <- paste0("rdata::", normalizePath(path, winslash = "/", mustWork = TRUE))
  if (exists(key, envir = .methylomni_asset_cache, inherits = FALSE)) {
    return(get(key, envir = .methylomni_asset_cache, inherits = FALSE))
  }
  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  out <- as.list(env)
  assign(key, out, envir = .methylomni_asset_cache)
  out
}

.load_pc_models <- function() {
  out <- list()
  for (i in 1:4) {
    z <- .load_rdata_resource(paste0("pcclock_model", i, ".RData"))[[paste0("pcc", i)]]
    out <- c(out, z)
  }
  out
}

.complex_required_probes <- function(info) {
  engine <- info$engine[[1L]]
  if (engine %in% c("grim_v1", "grim_v2")) {
    return(unique(as.character(.load_rdata_resource("mage_ref.RData")$GrimAge_CpG)))
  }
  if (engine == "dunedin_pace") {
    model <- .load_rdata_resource("mPOA_Models.RData")$mPOA_Models
    return(unique(c(as.character(model$gold_standard_probes), as.character(model$model_probes))))
  }
  if (engine == "pc_clock") return(names(.load_pc_models()$pcCpGs))
  if (engine == "epitoc1") {
    return(as.character(.load_rdata_resource("mage_ref.RData")$EpiToc_CpGs))
  }
  if (engine == "epitoc2") {
    return(rownames(.load_rdata_resource("mage_ref.RData")$EpiToc2_CpGs))
  }
  if (engine == "altumage") {
    return(.cached_rds(.complex_resource_path("AltumAge_R_native.rds"))$cpg)
  }
  if (engine == "miage") {
    return(as.character(read.csv(.complex_resource_path("MiAge.csv"),
                                  check.names = FALSE)$CpG))
  }
  if (engine == "haftorn_stability5") {
    return(c("cg04347477", "cg11387576", "cg25975961",
             "cg21180953", "cg18183624"))
  }
  if (engine == "gpage") return(.gpage_sites(info$clock_id[[1L]]))
  if (engine %in% c("epitoc3", "stemtoc", "stemtoc_vitro", "hypoclock",
                    "epicmit_hyper", "epicmit_hypo", "cortical_clock",
                    "bernabeu_cage", "dnam_fitage")) {
    return(.omniage_required_probes(info))
  }
  stop("Unknown complex engine: ", engine, call. = FALSE)
}

.complex_qc <- function(betaM, clock, required, min_coverage, hard_gate,
                        missing_policy, rescue_status = "QC_DWR_RESCUED",
                        max_missing = 0.15) {
  present <- intersect(required, rownames(betaM))
  structural <- length(present) / length(required)
  observed <- if (length(present)) colSums(is.finite(betaM[present, , drop = FALSE])) else rep(0L, ncol(betaM))
  total_observed <- observed
  missing_rate <- 1 - total_observed / length(required)
  status <- ifelse(missing_rate == 0, "QC_STRICT_PASS", "QC_DROPOUT_FAIL")
  rescue <- missing_policy != "strict" & missing_rate <= max_missing &
    structural >= min_coverage
  status[rescue & missing_rate > 0] <- rescue_status
  if (hard_gate && structural < min_coverage) status[] <- "HARD_COVERAGE_FAIL"
  data.frame(
    sample_id = colnames(betaM), clock_id = clock,
    structural_coverage = structural, observed_probe_count = observed,
    missing_rate = missing_rate, effective_weight_coverage = 1 - missing_rate,
    status = status, stringsAsFactors = FALSE
  )
}

.qc_allowed <- function(qc, extra = character()) {
  qc$status %in% c("QC_STRICT_PASS", extra)
}

.reference_complete <- function(betaM, required, reference, qc) {
  out <- matrix(NA_real_, nrow = length(required), ncol = ncol(betaM),
                dimnames = list(required, colnames(betaM)))
  present <- intersect(required, rownames(betaM))
  out[present, ] <- betaM[present, , drop = FALSE]
  for (i in seq_along(required)) {
    miss <- !is.finite(out[i, ])
    if (any(miss)) out[i, miss] <- reference[[required[[i]]]]
  }
  allowed <- .qc_allowed(qc, "QC_REFERENCE_IMPUTED")
  out[, !allowed] <- NA_real_
  out
}

.score_grim <- function(betaM, clock, chronAge, sexVec, missing_policy) {
  assets <- .load_rdata_resource("mage_ref.RData")
  model <- if (clock == "GrimAgeV1") assets$GrimAgeV1_model else assets$GrimAgeV2_model
  required <- unique(as.character(assets$GrimAge_CpG))
  qc <- .complex_qc(betaM, clock, required, 0.80, FALSE, missing_policy,
                    rescue_status = "QC_REFERENCE_IMPUTED")
  value <- rep(NA_real_, ncol(betaM)); names(value) <- colnames(betaM)
  if (is.null(chronAge) || is.null(sexVec)) {
    qc$status <- "MISSING_AGE_OR_SEX"
    return(list(value = value, raw = value, qc = qc, auxiliary = data.frame()))
  }
  ref <- setNames(as.numeric(assets$refmeth2$meth_mean), as.character(assets$refmeth2$cg))
  x <- .reference_complete(betaM, required, ref, qc)
  age_row <- matrix(chronAge, nrow = 1, dimnames = list("Age", colnames(betaM)))
  dnam <- rbind(x, age_row)
  pp <- data.frame(Age = as.numeric(chronAge), Female = as.numeric(sexVec == "Female"),
                   row.names = colnames(betaM), check.names = FALSE)
  component_names <- if (clock == "GrimAgeV1") {
    c("PACKYRS", "ADM", "B2M", "CystatinC", "GDF15", "Leptin", "PAI1", "TIMP1")
  } else {
    c("PACKYRS", "ADM", "B2M", "CystatinC", "GDF15", "Leptin", "PAI1", "TIMP1", "logA1C", "logCRP")
  }
  for (nm in component_names) {
    w <- model[[paste0(nm, ".model")]]
    intercept <- model[[paste0(nm, ".intercept")]]
    pp[[paste0("DNAm", nm)]] <- drop(w %*% dnam[names(w), , drop = FALSE]) + intercept
  }
  raw <- drop(as.matrix(pp[, model$components, drop = FALSE]) %*% model$GrimAge.model)
  tr <- model$GrimAge.transform
  value <- (((raw - tr[[3]]) / tr[[4]]) * tr[[2]]) + tr[[1]]
  names(value) <- names(raw) <- rownames(pp)
  value[!.qc_allowed(qc, "QC_REFERENCE_IMPUTED")] <- NA_real_
  raw[!is.finite(value)] <- NA_real_
  list(value = value, raw = raw, qc = qc, auxiliary = pp)
}

.pc_linear <- function(x, model, transform = FALSE) {
  y <- as.numeric(sweep(x, 2, model$center, "-") %*% model$model + model$intercept)
  if (transform) .anti_trafo(y) else y
}

.score_pc <- function(betaM, clock, chronAge, sexVec, missing_policy) {
  pcc <- .load_pc_models()
  required <- names(pcc$pcCpGs)
  qc <- .complex_qc(betaM, clock, required, 0.80, FALSE, missing_policy,
                    rescue_status = "QC_REFERENCE_IMPUTED")
  filled <- .reference_complete(betaM, required, pcc$pcCpGs, qc)
  x <- t(filled)
  value <- rep(NA_real_, nrow(x)); names(value) <- rownames(x)
  if (clock %in% c("PCHorvath1", "PCHorvath2", "PCHannum", "PCPhenoAge", "PCDNAmTL")) {
    value <- .pc_linear(x, pcc[[clock]], clock %in% c("PCHorvath1", "PCHorvath2"))
  } else if (clock == "PCGrimAge") {
    if (is.null(chronAge) || is.null(sexVec)) {
      qc$status <- "MISSING_AGE_OR_SEX"
    } else {
      pp <- cbind(Female = as.numeric(sexVec == "Female"), Age = as.numeric(chronAge))
      centered <- sweep(x, 2, pcc$PCGrimAge$center, "-")
      components <- c("PCPACKYRS", "PCADM", "PCB2M", "PCCystatinC", "PCGDF15",
                      "PCLeptin", "PCPAI1", "PCTIMP1")
      aux <- data.frame(Age = chronAge, Female = as.numeric(sexVec == "Female"))
      for (nm in components) {
        m <- pcc[[nm]]
        pf <- if (length(m$pfa) == 2L) pp else if (nm == "PCPAI1") pp[, 1, drop = FALSE] else pp[, 2, drop = FALSE]
        aux[[nm]] <- as.numeric(centered %*% m$model + pf %*% m$pfa + m$intercept)
      }
      value <- as.numeric(as.matrix(aux[, pcc$PCGrimAge$components, drop = FALSE]) %*%
                            pcc$PCGrimAge$model + pcc$PCGrimAge$intercept)
    }
  }
  names(value) <- rownames(x)
  value[!.qc_allowed(qc, "QC_REFERENCE_IMPUTED")] <- NA_real_
  list(value = value, raw = value, qc = qc, auxiliary = data.frame())
}

.normalize_to_target <- function(mat, target) {
  ref <- sort(as.numeric(target))
  out <- apply(mat, 2, function(x) ref[rank(x, ties.method = "first")])
  rownames(out) <- rownames(mat); colnames(out) <- colnames(mat)
  out
}

.score_dunedin_pace <- function(betaM, clock, missing_policy) {
  model <- .load_rdata_resource("mPOA_Models.RData")$mPOA_Models
  required <- unique(c(as.character(model$gold_standard_probes), as.character(model$model_probes)))
  qc <- .complex_qc(betaM, clock, required, 0.80, TRUE, missing_policy,
                    rescue_status = "QC_REFERENCE_IMPUTED")
  ref <- setNames(as.numeric(model$gold_standard_means), as.character(model$gold_standard_probes))
  x <- .reference_complete(betaM, as.character(model$gold_standard_probes), ref, qc)
  value <- rep(NA_real_, ncol(betaM)); names(value) <- colnames(betaM)
  allowed <- .qc_allowed(qc, "QC_REFERENCE_IMPUTED")
  if (any(allowed)) {
    norm <- .normalize_to_target(x[, allowed, drop = FALSE], model$gold_standard_means)
    value[allowed] <- model$model_intercept + colSums(norm[model$model_probes, , drop = FALSE] * model$model_weights)
  }
  list(value = value, raw = value, qc = qc, auxiliary = data.frame())
}

.score_epitoc <- function(betaM, clock, chronAge, missing_policy) {
  assets <- .load_rdata_resource("mage_ref.RData")
  if (clock == "EpiTOC1") {
    required <- as.character(assets$EpiToc_CpGs)
    qc <- .complex_qc(betaM, clock, required, 0.80, FALSE, missing_policy,
                      rescue_status = "QC_ZERO_FILLED")
    present <- intersect(required, rownames(betaM))
    x <- matrix(0, nrow = length(required), ncol = ncol(betaM),
                dimnames = list(required, colnames(betaM)))
    x[present, ] <- betaM[present, , drop = FALSE]
    # BioLearn/pandas treats per-sample NaN contributions as zero while keeping
    # the model's fixed denominator. Match that public reference behavior.
    x[!is.finite(x)] <- 0
    value <- colSums(x) / length(required)
    value[!.qc_allowed(qc, "QC_ZERO_FILLED")] <- NA_real_
    return(list(value = value, raw = value, qc = qc, auxiliary = data.frame()))
  }
  params <- assets$EpiToc2_CpGs
  required <- rownames(params)
  qc <- .complex_qc(betaM, clock, required, 0.80, FALSE, missing_policy,
                    rescue_status = "QC_ZERO_FILLED")
  present <- intersect(required, rownames(betaM))
  x <- matrix(0, nrow = length(required), ncol = ncol(betaM),
              dimnames = list(required, colnames(betaM)))
  x[present, ] <- betaM[present, , drop = FALSE]
  # BioLearn's EpiTOC2 reference explicitly converts NaN beta values to zero.
  x[!is.finite(x)] <- 0
  delta <- as.numeric(params[, 1]); beta0 <- as.numeric(params[, 2])
  tnsc <- colMeans(sweep(x, 1, beta0, "-") * (2 / (delta * (1 - beta0))))
  tnsc2 <- colMeans(x * (2 / delta))
  auxiliary <- data.frame(sample_id = colnames(betaM), TNSC = tnsc, TNSC2 = tnsc2,
                          stringsAsFactors = FALSE)
  if (!is.null(chronAge)) {
    auxiliary$irS <- tnsc / chronAge
    auxiliary$irS2 <- tnsc2 / chronAge
  }
  tnsc[!.qc_allowed(qc, "QC_ZERO_FILLED")] <- NA_real_
  list(value = tnsc, raw = tnsc, qc = qc, auxiliary = auxiliary)
}

.batch_norm_inference <- function(x, prefix, tensors, eps = 0.001) {
  mean <- tensors[[paste0(prefix, ".running_mean")]]
  variance <- tensors[[paste0(prefix, ".running_var")]]
  weight <- tensors[[paste0(prefix, ".weight")]]
  bias <- tensors[[paste0(prefix, ".bias")]]
  sweep(sweep(sweep(x, 2, mean, "-"), 2, sqrt(variance + eps), "/"), 2, weight, "*") +
    matrix(bias, nrow = nrow(x), ncol = length(bias), byrow = TRUE)
}

.linear_layer <- function(x, prefix, tensors) {
  w <- tensors[[paste0(prefix, ".weight")]]
  b <- tensors[[paste0(prefix, ".bias")]]
  sweep(x %*% t(w), 2, b, "+")
}

.selu <- function(x) {
  alpha <- 1.6732632423543772848170429916717
  scale <- 1.0507009873554804934193349852946
  scale * ifelse(x > 0, x, alpha * (exp(x) - 1))
}

.score_altumage <- function(betaM, clock, missing_policy) {
  asset <- .cached_rds(.complex_resource_path("AltumAge_R_native.rds"))
  required <- asset$cpg
  qc <- .complex_qc(betaM, clock, required, 0.85, TRUE, missing_policy,
                    rescue_status = "QC_ZERO_FILLED")
  x <- matrix(0, nrow = ncol(betaM), ncol = length(required),
              dimnames = list(colnames(betaM), required))
  present <- intersect(required, rownames(betaM))
  x[, present] <- t(betaM[present, , drop = FALSE])
  x[!is.finite(x)] <- 0
  x <- sweep(sweep(x, 2, asset$center, "-"), 2, asset$scale + 1e-8, "/")
  tns <- asset$tensors
  x <- .batch_norm_inference(x, "bn1", tns, asset$batchnorm_eps)
  x <- .selu(.linear_layer(x, "linear1", tns))
  x <- .batch_norm_inference(x, "bn2", tns, asset$batchnorm_eps)
  x <- .selu(.linear_layer(x, "linear2", tns))
  x <- .batch_norm_inference(x, "bn3", tns, asset$batchnorm_eps)
  x <- .selu(.linear_layer(x, "linear3", tns))
  x <- .batch_norm_inference(x, "bn4", tns, asset$batchnorm_eps)
  x <- .selu(.linear_layer(x, "linear4", tns))
  x <- .batch_norm_inference(x, "bn5", tns, asset$batchnorm_eps)
  x <- .selu(.linear_layer(x, "linear5", tns))
  x <- .batch_norm_inference(x, "bn6", tns, asset$batchnorm_eps)
  value <- as.numeric(.linear_layer(x, "linear6", tns)[, 1])
  names(value) <- colnames(betaM)
  value[!.qc_allowed(qc, "QC_ZERO_FILLED")] <- NA_real_
  list(value = value, raw = value, qc = qc, auxiliary = data.frame())
}

.score_miage <- function(betaM, clock, missing_policy) {
  params <- read.csv(.complex_resource_path("MiAge.csv"), check.names = FALSE)
  required <- as.character(params$CpG)
  qc <- .complex_qc(betaM, clock, required, 0.80, FALSE, missing_policy,
                    rescue_status = "QC_DWR_RESCUED")
  value <- setNames(rep(NA_real_, ncol(betaM)), colnames(betaM))
  allowed <- qc$status %in% c("QC_STRICT_PASS", "QC_DWR_RESCUED")
  for (j in which(allowed)) {
    present <- required %in% rownames(betaM)
    p <- params[present, , drop = FALSE]
    beta <- betaM[required[present], j]
    finite <- is.finite(beta)
    p <- p[finite, , drop = FALSE]
    beta <- beta[finite]
    if (!length(beta)) next
    objective <- function(n) {
      sum((p$c + p$b^(n - 1) * p$d - beta)^2)
    }
    value[[j]] <- optimize(objective, interval = c(10, 10000),
                           tol = 1e-8)$minimum
  }
  list(value = value, raw = value, qc = qc, auxiliary = data.frame())
}

.score_complex <- function(betaM, info, chronAge, sexVec, missing_policy) {
  if (info$engine %in% c("grim_v1", "grim_v2")) {
    return(.score_grim(betaM, info$clock_id, chronAge, sexVec, missing_policy))
  }
  if (info$engine == "pc_clock") {
    return(.score_pc(betaM, info$clock_id, chronAge, sexVec, missing_policy))
  }
  if (info$engine == "dunedin_pace") {
    return(.score_dunedin_pace(betaM, info$clock_id, missing_policy))
  }
  if (info$engine %in% c("epitoc1", "epitoc2")) {
    return(.score_epitoc(betaM, info$clock_id, chronAge, missing_policy))
  }
  if (info$engine == "altumage") {
    return(.score_altumage(betaM, info$clock_id, missing_policy))
  }
  if (info$engine == "miage") {
    return(.score_miage(betaM, info$clock_id, missing_policy))
  }
  if (info$engine == "haftorn_stability5") {
    return(.score_haftorn_stability5(betaM, info$clock_id, missing_policy))
  }
  if (info$engine == "gpage") {
    return(.score_gpage(betaM, info, missing_policy))
  }
  if (info$engine %in% c("epitoc3", "stemtoc", "stemtoc_vitro", "hypoclock",
                         "epicmit_hyper", "epicmit_hypo", "cortical_clock",
                         "bernabeu_cage", "dnam_fitage")) {
    return(.score_omniage_native(betaM, info, chronAge, sexVec, missing_policy))
  }
  stop("Unknown complex engine: ", info$engine, call. = FALSE)
}
