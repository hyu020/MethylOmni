.validate_beta_matrix <- function(betaM, requireColnames = TRUE,
                                  betaTolerance = 0.001) {
  betaM <- as.matrix(betaM)
  if (!is.numeric(betaM)) {
    stop("`betaM` must be a numeric DNA methylation beta-value matrix.", call. = FALSE)
  }
  if (is.null(rownames(betaM))) {
    stop("`betaM` must contain CpG probe identifiers in rownames(betaM).", call. = FALSE)
  }
  if (anyNA(rownames(betaM)) || any(!nzchar(rownames(betaM)))) {
    stop("All CpG probe identifiers in rownames(betaM) must be non-missing and non-empty.", call. = FALSE)
  }
  if (anyDuplicated(rownames(betaM))) {
    stop("CpG probe identifiers in rownames(betaM) must be unique.", call. = FALSE)
  }
  if (requireColnames && is.null(colnames(betaM))) {
    stop("`betaM` must contain sample identifiers in colnames(betaM).", call. = FALSE)
  }
  if (!is.null(colnames(betaM))) {
    if (anyNA(colnames(betaM)) || any(!nzchar(colnames(betaM)))) {
      stop("All sample identifiers in colnames(betaM) must be non-missing and non-empty.", call. = FALSE)
    }
    if (anyDuplicated(colnames(betaM))) {
      stop("Sample identifiers in colnames(betaM) must be unique.", call. = FALSE)
    }
  }
  observed <- betaM[is.finite(betaM)]
  if (length(observed) && (min(observed) < -betaTolerance || max(observed) > 1 + betaTolerance)) {
    stop("`betaM` contains values outside [0,1] and appears not to contain beta values.", call. = FALSE)
  }
  betaM
}

.validate_sample_names <- function(x, sampleNames, argumentName,
                                   reorder = FALSE, allowUnnamed = TRUE) {
  xNames <- names(x)
  if (is.null(xNames)) {
    if (!allowUnnamed) {
      stop(sprintf("`%s` must be named and aligned to colnames(betaM).", argumentName), call. = FALSE)
    }
    if (length(x) != length(sampleNames)) {
      stop(sprintf("`%s` must contain exactly one value for each sample in betaM.", argumentName), call. = FALSE)
    }
    warning(sprintf("`%s` has no sample names and is matched to betaM columns by position.", argumentName), call. = FALSE)
    names(x) <- sampleNames
    return(x)
  }
  if (anyNA(xNames) || any(!nzchar(xNames)) || anyDuplicated(xNames)) {
    stop(sprintf("names(%s) must be non-missing, non-empty, and unique.", argumentName), call. = FALSE)
  }
  if (reorder) {
    if (!setequal(xNames, sampleNames)) {
      stop(sprintf("names(%s) must contain exactly colnames(betaM).", argumentName), call. = FALSE)
    }
    x <- x[sampleNames]
  } else if (!identical(xNames, sampleNames)) {
    stop(sprintf("names(%s) must be identical to colnames(betaM), including order.", argumentName), call. = FALSE)
  }
  x
}

.validate_age <- function(age, sampleNames, argumentName = "chronAge",
                          reorder = FALSE, allowUnnamed = TRUE,
                          allowMissing = FALSE) {
  if (!is.numeric(age) || length(age) != length(sampleNames)) {
    stop(sprintf("`%s` must be numeric with exactly one value per sample.", argumentName), call. = FALSE)
  }
  if (!isTRUE(allowMissing) && (anyNA(age) || any(!is.finite(age)))) {
    stop(sprintf("`%s` must not contain missing or non-finite values.", argumentName), call. = FALSE)
  }
  if (isTRUE(allowMissing) && any(is.infinite(age))) {
    stop(sprintf("`%s` may contain NA but not infinite values.", argumentName), call. = FALSE)
  }
  .validate_sample_names(age, sampleNames, argumentName, reorder, allowUnnamed)
}

.validate_sex <- function(sexVec, sampleNames, reorder = FALSE,
                          allowUnnamed = TRUE, allowMissing = FALSE) {
  oldNames <- names(sexVec)
  sexVec <- as.character(sexVec)
  names(sexVec) <- oldNames
  allowed <- sexVec %in% c("Male", "Female") | (isTRUE(allowMissing) & is.na(sexVec))
  if (length(sexVec) != length(sampleNames) || any(!allowed)) {
    stop("`sexVec` must contain one `Male`, `Female`, or permitted NA value per sample.", call. = FALSE)
  }
  .validate_sample_names(sexVec, sampleNames, "sexVec", reorder, allowUnnamed)
}

#' Audit a methylation beta matrix
#' @param betaM Numeric beta matrix with CpGs in rows and samples in columns.
#' @param platform Optional platform label.
#' @export
audit_input <- function(betaM, platform = NULL) {
  betaM <- .validate_beta_matrix(betaM)
  finite <- is.finite(betaM)
  finite_fraction <- mean(finite)
  status <- if (!any(finite)) "ALERT_NO_FINITE_BETA" else
    if (finite_fraction < 0.80) "WARNING_HIGH_MISSINGNESS" else
      if (finite_fraction < 1) "WARNING_MISSING_BETA" else "PASS"
  data.frame(
    n_probes = nrow(betaM), n_samples = ncol(betaM),
    missing_fraction = mean(!finite),
    finite_fraction = finite_fraction,
    beta_min = if (any(finite)) min(betaM[finite]) else NA_real_,
    beta_max = if (any(finite)) max(betaM[finite]) else NA_real_,
    platform = if (is.null(platform)) NA_character_ else as.character(platform)[1L],
    orientation = "CpG_by_sample", status = status,
    pass = any(finite), stringsAsFactors = FALSE
  )
}
