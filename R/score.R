.methylomni_weight_cache <- new.env(parent = emptyenv())

.read_weight_table <- function(path) {
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  info <- file.info(path)
  key <- paste(path, info$size, as.numeric(info$mtime), sep = "|")
  if (exists(key, envir = .methylomni_weight_cache, inherits = FALSE)) {
    return(get(key, envir = .methylomni_weight_cache, inherits = FALSE))
  }
  z <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  needed <- c("probe", "coefficient")
  if (!all(needed %in% names(z))) stop("Weight table requires probe and coefficient columns.", call. = FALSE)
  z$probe <- as.character(z$probe)
  z$coefficient <- as.numeric(z$coefficient)
  if (anyNA(z$probe) || any(!nzchar(z$probe)) || anyNA(z$coefficient)) {
    stop("Invalid probe or coefficient in weight table: ", path, call. = FALSE)
  }
  assign(key, z, envir = .methylomni_weight_cache)
  z
}

#' Load clock weights
#' @param clock Clock identifier.
#' @param resource_dir Optional directory containing coefficient CSV files.
#' @return A data frame with at least `probe` and `coefficient` columns.
#' @examples
#' if (requireNamespace("MethylOmniData", quietly = TRUE)) {
#'   head(load_clock_weights("Horvath2013"))
#' }
#' @export
load_clock_weights <- function(clock, resource_dir = getOption("MethylOmni.resource_dir")) {
  info <- clock_info(clock)
  if (!is.null(resource_dir)) {
    path <- file.path(resource_dir, info$resource_file)
    if (file.exists(path)) return(.read_weight_table(path))
  }
  if (requireNamespace("MethylOmniData", quietly = TRUE)) {
    path <- MethylOmniData::clock_resource_path(clock)
    exact <- path[basename(path) == info$resource_file[[1L]]]
    if (length(exact) == 1L && nzchar(exact) && file.exists(exact)) {
      return(.read_weight_table(exact))
    }
  }
  bundled <- system.file("extdata", "weights", info$resource_file, package = "MethylOmni")
  if (nzchar(bundled) && file.exists(bundled)) return(.read_weight_table(bundled))
  stop("No coefficient resource found for ", clock,
       ". Install MethylOmniData or set options(MethylOmni.resource_dir=...).", call. = FALSE)
}

.split_weights <- function(z) {
  intercept_flag <- grepl("intercept", z$probe, ignore.case = TRUE)
  if ("role" %in% names(z)) {
    intercept_flag <- intercept_flag | tolower(z$role) == "intercept"
  }
  intercept <- if (any(intercept_flag)) sum(z$coefficient[intercept_flag]) else 0
  w <- z$coefficient[!intercept_flag]
  names(w) <- z$probe[!intercept_flag]
  if (anyDuplicated(names(w))) stop("Coefficient table has duplicate probes.", call. = FALSE)
  list(intercept = intercept, weights = w)
}

.anti_trafo <- function(x, adultAge = 20) {
  ifelse(x < 0, (1 + adultAge) * exp(x) - 1, (1 + adultAge) * x + adultAge)
}

.apply_output_transform <- function(x, transform) {
  switch(transform,
    identity = x,
    anti_trafo = .anti_trafo(x),
    anti_trafo_divide_12 = .anti_trafo(x) / 12,
    divide_7 = x / 7,
    sample_zscore = x,
    stop("Unknown output transform: ", transform, call. = FALSE)
  )
}

.clock_resource_metadata <- function(clock, info) {
  out <- list(resource_id = NA_character_, resource_hash = NA_character_)
  if (!requireNamespace("MethylOmniData", quietly = TRUE)) return(out)
  manifest <- MethylOmniData::methylomni_data_manifest()
  if (!nrow(manifest) || !all(c("clock_ids", "resource_id", "sha256") %in% names(manifest))) return(out)
  ids <- strsplit(as.character(manifest$clock_ids), "|", fixed = TRUE)
  hit <- which(vapply(ids, function(x) clock %in% x, logical(1)))
  if (!length(hit)) return(out)
  if (length(hit) > 1L && "file" %in% names(manifest)) {
    exact <- hit[as.character(manifest$file[hit]) == as.character(info$resource_file[[1L]])]
    if (length(exact)) hit <- exact
  }
  hit <- hit[[1L]]
  list(resource_id = as.character(manifest$resource_id[[hit]]),
       resource_hash = as.character(manifest$sha256[[hit]]))
}

.methylomni_version <- function() {
  tryCatch(as.character(utils::packageVersion("MethylOmni")),
           error = function(e) "development")
}

#' Report required-probe coverage
#' @param betaM CpG-by-sample beta matrix.
#' @param clock Clock identifier.
#' @param weights Optional weight table.
#' @export
coverage_report <- function(betaM, clock, weights = NULL) {
  betaM <- .validate_beta_matrix(betaM)
  info <- clock_info(clock)
  required <- if (info$engine[[1L]] %in% c("linear", "globalclock")) {
    if (is.null(weights)) weights <- load_clock_weights(clock)
    names(.split_weights(weights)$weights)
  } else {
    .complex_required_probes(info)
  }
  present <- intersect(required, rownames(betaM))
  missing <- setdiff(required, rownames(betaM))
  data.frame(
    clock_id = clock, required = length(required), observed = length(present),
    coverage = length(present) / length(required),
    missing_probe_count = length(missing),
    missing_probes = paste(missing, collapse = ";"), stringsAsFactors = FALSE
  )
}

.score_linear <- function(betaM, info, weights,
                          missing_policy = c("strict", "dwr", "row_mean"),
                          max_missing = 0.15, min_ewc = 0.85) {
  missing_policy <- match.arg(missing_policy)
  # These 450K-era gestational-age models can lose 15-20% of sites after
  # standard EPIC filtering. DWR may extend to 20% only while EWC remains >=0.85.
  if (info$clock_id %in% c("Knight2016", "Bohlin_US2016")) {
    max_missing <- max(max_missing, 0.20)
  }
  sw <- .split_weights(weights)
  w <- sw$weights
  present <- intersect(names(w), rownames(betaM))
  structural_coverage <- length(present) / length(w)
  n <- ncol(betaM)
  value <- raw <- rep(NA_real_, n); names(value) <- names(raw) <- colnames(betaM)
  status <- rep("QC_DROPOUT_FAIL", n)
  ewc <- missing_rate <- rep(NA_real_, n)
  observed_n <- integer(n)
  if (!length(present)) {
    return(list(value = value, raw = raw, qc = data.frame(
      sample_id = colnames(betaM), clock_id = info$clock_id,
      structural_coverage = structural_coverage, observed_probe_count = 0L,
      missing_rate = 1, effective_weight_coverage = 0,
      status = status, stringsAsFactors = FALSE)))
  }
  x <- betaM[present, , drop = FALSE]
  wp <- w[present]
  if (info$transform == "sample_zscore") {
    all_x <- betaM
    mu <- colMeans(all_x, na.rm = TRUE)
    sdv <- apply(all_x, 2, stats::sd, na.rm = TRUE)
    x <- sweep(sweep(x, 2, mu, "-"), 2, sdv, "/")
  }
  originally_finite <- is.finite(x)
  if (missing_policy == "row_mean") {
    for (i in seq_len(nrow(x))) {
      miss <- !is.finite(x[i, ])
      if (any(miss)) {
        fill <- stats::median(x[i, !miss], na.rm = TRUE)
        if (is.finite(fill)) x[i, miss] <- fill
      }
    }
  }
  abs_total <- sum(abs(w))
  for (j in seq_len(n)) {
    original_ok <- originally_finite[, j]
    ok <- is.finite(x[, j])
    observed_n[j] <- sum(original_ok)
    missing_rate[j] <- 1 - observed_n[j] / length(w)
    ewc[j] <- if (abs_total > 0) sum(abs(wp[original_ok])) / abs_total else observed_n[j] / length(w)
    hard_fail <- isTRUE(info$hard_coverage_gate) && structural_coverage < info$min_coverage
    if (hard_fail) {
      status[j] <- "HARD_COVERAGE_FAIL"
      next
    }
    if (missing_policy == "strict" && missing_rate[j] > 0) next
    if (missing_policy == "dwr" && (missing_rate[j] > max_missing || ewc[j] < min_ewc)) next
    if (!any(ok)) next
    multiplier <- if (missing_policy == "dwr" && ewc[j] > 0) 1 / ewc[j] else 1
    raw[j] <- sw$intercept + multiplier * sum(x[ok, j] * wp[ok])
    value[j] <- .apply_output_transform(raw[j], info$transform)
    status[j] <- if (missing_rate[j] == 0) "QC_STRICT_PASS" else
      if (missing_policy == "dwr") "QC_DWR_RESCUED" else "QC_IMPUTED_PASS"
  }
  list(
    value = value, raw = raw,
    qc = data.frame(
      sample_id = colnames(betaM), clock_id = info$clock_id,
      structural_coverage = structural_coverage, observed_probe_count = observed_n,
      missing_rate = missing_rate, effective_weight_coverage = ewc,
      status = status, stringsAsFactors = FALSE
    )
  )
}

#' Compute one DNA methylation clock
#' @param betaM Numeric beta matrix with CpGs in rows and samples in columns.
#' @param clock Clock identifier from [clock_catalog()].
#' @param chronAge Optional chronological age vector aligned to samples.
#' @param sexVec Optional `Male`/`Female` vector aligned to samples.
#' @param gestAge Optional gestational-age vector in weeks.
#' @param tissue Optional tissue label used by Compatibility_Index.
#' @param platform Optional array platform label.
#' @param missing_policy Missing-probe policy: strict, dwr, row_mean, or
#'   training_median. GlobalClock supports strict and training_median only.
#' @param reorder_covariates Reorder named sample covariates by sample ID.
#' @param resource_dir Optional coefficient directory.
#' @param return_eaa Compute DeltaAge and ResidualEAA when age is supplied.
#' @param ... Reserved for model-specific options.
#' @export
compute_clock <- function(betaM, clock, chronAge = NULL, sexVec = NULL, gestAge = NULL,
                          tissue = NULL, platform = NULL,
                          missing_policy = c("strict", "dwr", "row_mean", "training_median"),
                          reorder_covariates = FALSE, resource_dir = getOption("MethylOmni.resource_dir"),
                          return_eaa = TRUE, ...) {
  call <- match.call()
  betaM <- .validate_beta_matrix(betaM)
  samples <- colnames(betaM)
  if (!is.null(chronAge)) chronAge <- .validate_age(
    chronAge, samples, "chronAge", reorder_covariates, allowMissing = TRUE)
  if (!is.null(sexVec)) sexVec <- .validate_sex(
    sexVec, samples, reorder_covariates, allowMissing = TRUE)
  if (!is.null(gestAge)) gestAge <- .validate_age(
    gestAge, samples, "gestAge", reorder_covariates, allowMissing = TRUE)
  info <- clock_info(clock)
  missing_policy <- match.arg(missing_policy)
  age_sex_dependency <- clock %in% c("GrimAgeV1", "GrimAgeV2", "PCGrimAge", "DNAmFitAge2023")
  dependency_missing <- rep(FALSE, length(samples))
  score_age <- chronAge
  score_sex <- sexVec
  if (age_sex_dependency && !is.null(chronAge) && !is.null(sexVec)) {
    dependency_missing <- !is.finite(chronAge) | is.na(sexVec)
    score_age[dependency_missing] <- 0
    score_sex[dependency_missing] <- "Female"
  }
  score <- if (info$engine == "globalclock") {
    weights <- load_clock_weights(clock, resource_dir)
    .score_globalclock(betaM, info, weights, missing_policy)
  } else if (missing_policy == "training_median") {
    .score_unsupported_policy(betaM, info)
  } else if (info$engine == "linear") {
    weights <- load_clock_weights(clock, resource_dir)
    .score_linear(betaM, info, weights, missing_policy)
  } else {
    .score_complex(betaM, info, score_age, score_sex, missing_policy)
  }
  if (age_sex_dependency && (is.null(chronAge) || is.null(sexVec))) {
    dependency_missing[] <- TRUE
  }
  if (any(dependency_missing)) {
    score$value[dependency_missing] <- NA_real_
    score$raw[dependency_missing] <- NA_real_
    score$qc$status[dependency_missing] <- "MISSING_AGE_OR_SEX"
    if (is.data.frame(score$auxiliary) && nrow(score$auxiliary) == length(samples)) {
      score$auxiliary[dependency_missing, ] <- NA
    }
  }
  sample_coverage <- 1 - score$qc$missing_rate
  rescue_method <- .rescue_from_qc(score$qc$status, missing_policy)
  implied_required <- ifelse(sample_coverage > 0,
                             round(score$qc$observed_probe_count / sample_coverage), NA_real_)
  if (!is.null(score$required_probe_count)) implied_required[] <- score$required_probe_count
  n_imputed <- ifelse(rescue_method == "none", 0L,
                      pmax(0, implied_required - score$qc$observed_probe_count))
  score$qc$sample_coverage <- sample_coverage
  score$qc$rescue_method <- rescue_method
  score$qc$n_imputed <- as.integer(n_imputed)
  score$qc$required_probe_count <- as.integer(implied_required)
  score$qc$missing_probe_count <- as.integer(implied_required - score$qc$observed_probe_count)
  resource <- .clock_resource_metadata(clock, info)
  validation_tier <- if ("validation_tier" %in% names(info)) {
    as.character(info$validation_tier[[1L]])
  } else "UNASSIGNED"
  custom_globalclock <- info$engine == "globalclock" && !is.null(resource_dir) &&
    file.exists(file.path(resource_dir, info$resource_file[[1L]]))
  if (custom_globalclock) {
    resource <- list(resource_id = "user_supplied", resource_hash = NA_character_)
    validation_tier <- "C"
  }
  comp <- compatibility_index(
    clock = clock, tissue = tissue, platform = platform,
    chronAge = chronAge, gestAge = gestAge,
    coverage = score$qc$structural_coverage,
    sample_ids = samples, sample_coverage = sample_coverage,
    effective_weight_coverage = score$qc$effective_weight_coverage,
    qc_status = score$qc$status, rescue_method = rescue_method,
    n_imputed = n_imputed, score = score$value,
    validation_tier = validation_tier,
    model_version = .methylomni_version(), resource_hash = resource$resource_hash
  )
  eaa <- data.frame()
  if (isTRUE(return_eaa) && !is.null(chronAge) && info$target == "chronological_age" &&
      (info$engine == "globalclock" || any(is.finite(score$value) & is.finite(chronAge)))) {
    eaa <- compute_eaa(score$value, chronAge, clock_id = clock)
  }
  if (isTRUE(return_eaa) && !is.null(gestAge) && info$target == "gestational_age" &&
      any(is.finite(score$value) & is.finite(gestAge))) {
    eaa <- compute_gaa(score$value, gestAge, clock_id = clock)
  }
  eaa <- .attach_eaa_qc(eaa, score$qc)
  structure(list(
    score = score$value, raw_score = score$raw, qc = score$qc,
    auxiliary = score$auxiliary,
    compatibility = comp, eaa = eaa, clock = info,
    provenance = data.frame(clock_id = clock,
      backend = if (info$engine == "haftorn_stability5") "mgcv_optional" else
        if (info$engine == "gpage") "gpage_python_optional" else "r_native",
      engine = info$engine, implementation_state = info$implementation_state,
      validation_tier = validation_tier, model_version = .methylomni_version(),
      resource_id = resource$resource_id, resource_file = info$resource_file,
      resource_hash = resource$resource_hash,
      model_definition_id = if (custom_globalclock) "user_supplied" else info$model_definition_id,
      model_source_version = if (custom_globalclock) NA_character_ else info$model_source_version,
      stringsAsFactors = FALSE), call = call
  ), class = "methylomni_clock_result")
}

#' Compute multiple DNA methylation clocks
#' @inheritParams compute_clock
#' @param clockNames Character clock identifiers or `all`.
#' @param batch_size Optional positive integer number of samples per processing
#'   chunk. Scores and QC are combined in original sample order; cohort-level
#'   EAA/GAA residuals are calculated only after all chunks are recombined.
#' @export
compute_clocks <- function(betaM, clockNames = "all", chronAge = NULL,
                           sexVec = NULL, gestAge = NULL, tissue = NULL, platform = NULL,
                           missing_policy = c("strict", "dwr", "row_mean", "training_median"),
                           reorder_covariates = FALSE,
                           resource_dir = getOption("MethylOmni.resource_dir"),
                           return_eaa = TRUE, batch_size = NULL, ...) {
  call <- match.call()
  missing_policy <- match.arg(missing_policy)
  betaM <- .validate_beta_matrix(betaM)
  samples <- colnames(betaM)
  if (!is.null(chronAge)) chronAge <- .validate_age(
    chronAge, samples, "chronAge", reorder_covariates, allowMissing = TRUE)
  if (!is.null(sexVec)) sexVec <- .validate_sex(
    sexVec, samples, reorder_covariates, allowMissing = TRUE)
  if (!is.null(gestAge)) gestAge <- .validate_age(
    gestAge, samples, "gestAge", reorder_covariates, allowMissing = TRUE)
  if (length(clockNames) == 1L && clockNames == "all") clockNames <- clock_catalog()$clock_id
  bad <- setdiff(clockNames, clock_catalog()$clock_id)
  if (length(bad)) stop("Unknown clock(s): ", paste(bad, collapse = ", "), call. = FALSE)
  if (!is.null(batch_size)) {
    if (!is.numeric(batch_size) || length(batch_size) != 1L ||
        !is.finite(batch_size) || batch_size < 1 || batch_size != as.integer(batch_size)) {
      stop("`batch_size` must be NULL or a positive integer.", call. = FALSE)
    }
    batch_size <- as.integer(batch_size)
  }
  if (!is.null(batch_size) && ncol(betaM) > batch_size) {
    groups <- split(seq_len(ncol(betaM)), ceiling(seq_len(ncol(betaM)) / batch_size))
    chunks <- lapply(groups, function(idx) compute_clocks(
      betaM[, idx, drop = FALSE], clockNames = clockNames,
      chronAge = if (is.null(chronAge)) NULL else chronAge[idx],
      sexVec = if (is.null(sexVec)) NULL else sexVec[idx],
      gestAge = if (is.null(gestAge)) NULL else gestAge[idx],
      tissue = tissue, platform = platform, missing_policy = missing_policy,
      reorder_covariates = FALSE, resource_dir = resource_dir,
      return_eaa = FALSE, batch_size = NULL, ...
    ))
    scores <- do.call(rbind, lapply(chunks, methods::slot, "scores"))
    rownames(scores) <- NULL
    qc <- do.call(rbind, lapply(chunks, methods::slot, "qc")); rownames(qc) <- NULL
    comp <- do.call(rbind, lapply(chunks, methods::slot, "compatibility")); rownames(comp) <- NULL
    prov <- unique(do.call(rbind, lapply(chunks, methods::slot, "provenance"))); rownames(prov) <- NULL
    eaa_rows <- list()
    if (isTRUE(return_eaa)) {
      for (id in clockNames) {
        info <- clock_info(id)
        value <- setNames(scores[[id]], scores$sample_id)
        if (!is.null(chronAge) && info$target == "chronological_age" &&
            (info$engine == "globalclock" || any(is.finite(value) & is.finite(chronAge)))) {
          eaa_rows[[id]] <- compute_eaa(value, chronAge, clock_id = id)
        }
        if (!is.null(gestAge) && info$target == "gestational_age" &&
            any(is.finite(value) & is.finite(gestAge))) {
          eaa_rows[[id]] <- compute_gaa(value, gestAge, clock_id = id)
        }
        if (!is.null(eaa_rows[[id]])) {
          eaa_rows[[id]] <- .attach_eaa_qc(eaa_rows[[id]], qc[qc$clock_id == id, , drop = FALSE])
        }
      }
    }
    eaa <- .bind_eaa_rows(eaa_rows)
    return(methods::new(
      "MethylOmniResult", scores = scores, qc = qc, compatibility = comp,
      eaa = eaa, provenance = prov,
      status = sprintf("completed_in_%d_chunks", length(chunks)), call = call
    ))
  }
  results <- lapply(clockNames, function(id) compute_clock(
    betaM, id, chronAge, sexVec, gestAge, tissue, platform, missing_policy,
    reorder_covariates = FALSE, resource_dir = resource_dir, return_eaa = return_eaa, ...
  ))
  names(results) <- clockNames
  scores <- data.frame(sample_id = samples, stringsAsFactors = FALSE)
  for (id in clockNames) scores[[id]] <- unname(results[[id]]$score)
  qc <- do.call(rbind, lapply(results, `[[`, "qc")); rownames(qc) <- NULL
  comp <- do.call(rbind, lapply(results, `[[`, "compatibility")); rownames(comp) <- NULL
  prov <- do.call(rbind, lapply(results, `[[`, "provenance")); rownames(prov) <- NULL
  eaa <- .bind_eaa_rows(lapply(results, `[[`, "eaa"))
  methods::new("MethylOmniResult", scores = scores, qc = qc,
               compatibility = comp, eaa = eaa, provenance = prov,
               status = "completed_with_explicit_qc", call = call)
}

#' OmniAge-compatible all-clock alias
#' @inheritParams compute_clocks
#' @param minCoverage Minimum coverage retained for returned clocks.
#' @param verbose Emit progress messages.
#' @export
epiMarker <- function(betaM, clockNames = "all", chronAge = NULL, sexVec = NULL,
                      minCoverage = 0.5, verbose = TRUE, ...) {
  if (!is.numeric(minCoverage) || length(minCoverage) != 1L ||
      !is.finite(minCoverage) || minCoverage < 0 || minCoverage > 1) {
    stop("`minCoverage` must be a single number in [0,1].", call. = FALSE)
  }
  ans <- compute_clocks(betaM, clockNames, chronAge, sexVec, ...)
  requested <- setdiff(names(ans@scores), "sample_id")
  coverage <- vapply(requested, function(id) {
    z <- ans@qc$structural_coverage[ans@qc$clock_id == id]
    if (!length(z) || all(!is.finite(z))) NA_real_ else min(z, na.rm = TRUE)
  }, numeric(1))
  keep <- requested[is.finite(coverage) & coverage >= minCoverage]
  ans@scores <- ans@scores[, c("sample_id", keep), drop = FALSE]
  ans@qc <- ans@qc[ans@qc$clock_id %in% keep, , drop = FALSE]
  ans@compatibility <- ans@compatibility[
    ans@compatibility$clock_id %in% keep, , drop = FALSE
  ]
  ans@provenance <- ans@provenance[
    ans@provenance$clock_id %in% keep, , drop = FALSE
  ]
  if (nrow(ans@eaa) && "clock_id" %in% names(ans@eaa)) {
    ans@eaa <- ans@eaa[ans@eaa$clock_id %in% keep, , drop = FALSE]
  }
  ans@status <- sprintf("completed_with_coverage_filter_%d_of_%d_retained",
                        length(keep), length(requested))
  if (verbose) message("MethylOmni computed ", ncol(ans@scores) - 1L, " clock(s).")
  ans
}
