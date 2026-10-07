.score_globalclock <- function(betaM, info, weights, missing_policy) {
  model <- .split_weights(weights)
  w <- model$weights
  if (!length(w) || any(!is.finite(w)) || !is.finite(model$intercept) ||
      sum(abs(w)) <= 0) {
    stop("GlobalClock requires finite coefficients and an intercept.", call. = FALSE)
  }
  required <- names(w)
  n <- ncol(betaM)
  present <- intersect(required, rownames(betaM))
  x <- matrix(NA_real_, length(w), n,
              dimnames = list(required, colnames(betaM)))
  x[present, ] <- betaM[present, , drop = FALSE]
  observed <- is.finite(x) & x >= 0 & x <= 1
  count <- colSums(observed)
  coverage <- count / length(w)
  ewc <- as.numeric(crossprod(abs(w), observed)) / sum(abs(w))
  complete <- count == length(w)
  value <- rep(NA_real_, n)
  names(value) <- colnames(betaM)
  status <- rep("QC_DROPOUT_FAIL", n)
  status[count == 0] <- "QC_NO_FINITE_REQUIRED_PROBES"
  if (!missing_policy %in% c("strict", "training_median")) {
    status[] <- "NOT_COMPUTABLE_UNSUPPORTED_MISSING_POLICY"
  } else {
    value[complete] <- model$intercept +
      as.numeric(crossprod(w, x[, complete, drop = FALSE]))
    status[complete] <- "QC_STRICT_PASS"
    if (missing_policy == "training_median") {
      if (!"training_median" %in% names(weights)) {
        stop("GlobalClock coefficient resources must include training_median.", call. = FALSE)
      }
      med <- weights$training_median[match(required, weights$probe)]
      valid_med <- is.finite(med) & med >= 0 & med <= 1
      repairable <- colSums(observed |
        matrix(valid_med, length(w), n)) == length(w)
      eligible <- !complete & coverage >= 0.80 & ewc >= 0.90 & repairable
      x[!observed] <- matrix(med, length(w), n)[!observed]
      value[eligible] <- model$intercept +
        as.numeric(crossprod(w, x[, eligible, drop = FALSE]))
      status[eligible] <- "QC_TRAINING_MEDIAN_REFERENCE_IMPUTED"
    }
  }
  list(value = value, raw = value, required_probe_count = length(w),
       qc = data.frame(sample_id = colnames(betaM), clock_id = info$clock_id,
         structural_coverage = length(present) / length(w),
         observed_probe_count = as.integer(count), missing_rate = 1 - coverage,
         effective_weight_coverage = ewc, status = status,
         stringsAsFactors = FALSE))
}

.score_unsupported_policy <- function(betaM, info) {
  required <- tryCatch(.required_probes_for_clock(info$clock_id),
                       error = function(e) character())
  n <- ncol(betaM)
  present <- intersect(required, rownames(betaM))
  observed <- if (length(present)) colSums(is.finite(betaM[present, , drop = FALSE])) else integer(n)
  coverage <- if (length(required)) observed / length(required) else rep(NA_real_, n)
  value <- stats::setNames(rep(NA_real_, n), colnames(betaM))
  list(value = value, raw = value, required_probe_count = length(required),
       qc = data.frame(sample_id = colnames(betaM), clock_id = info$clock_id,
         structural_coverage = if (length(required)) length(present) / length(required) else NA_real_,
         observed_probe_count = as.integer(observed), missing_rate = 1 - coverage,
         effective_weight_coverage = NA_real_,
         status = "NOT_COMPUTABLE_UNSUPPORTED_MISSING_POLICY",
         stringsAsFactors = FALSE))
}

.attach_eaa_qc <- function(eaa, qc) {
  if (!nrow(eaa)) return(eaa)
  idx <- match(eaa$sample_id, qc$sample_id)
  eaa$scoring_status <- qc$status[idx]
  eaa$rescue_method <- qc$rescue_method[idx]
  eaa$n_imputed <- qc$n_imputed[idx]
  eaa
}

.bind_eaa_rows <- function(rows) {
  rows <- rows[vapply(rows, nrow, integer(1)) > 0L]
  if (!length(rows)) return(data.frame())
  columns <- unique(unlist(lapply(rows, names)))
  rows <- lapply(rows, function(x) {
    for (nm in setdiff(columns, names(x))) x[[nm]] <- NA
    x[, columns, drop = FALSE]
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
