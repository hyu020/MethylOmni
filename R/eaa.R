.validate_score_age_pair <- function(clockAge, age, ageName = "chronAge",
                                     reorder = FALSE) {
  if (!is.numeric(clockAge) || !length(clockAge) || all(!is.finite(clockAge))) {
    stop("`clockAge` must be numeric and contain at least one finite value.", call. = FALSE)
  }
  sampleNames <- names(clockAge)
  if (is.null(sampleNames)) sampleNames <- paste0("sample_", seq_along(clockAge))
  names(clockAge) <- sampleNames
  age <- .validate_age(age, sampleNames, ageName, reorder = reorder, allowUnnamed = TRUE)
  list(clockAge = clockAge, age = age, sampleNames = sampleNames)
}

.validate_cell_counts <- function(cellCounts, sampleNames, reorder = FALSE) {
  x <- as.matrix(cellCounts)
  if (!is.numeric(x) || nrow(x) != length(sampleNames) || is.null(colnames(x))) {
    stop("`cellCounts` must be a numeric sample-by-cell-type matrix.", call. = FALSE)
  }
  if (is.null(rownames(x))) {
    warning("`cellCounts` has no sample names and is matched by row position.", call. = FALSE)
    rownames(x) <- sampleNames
  } else if (reorder) {
    if (!setequal(rownames(x), sampleNames)) stop("rownames(cellCounts) must match samples.", call. = FALSE)
    x <- x[sampleNames, , drop = FALSE]
  } else if (!identical(rownames(x), sampleNames)) {
    stop("rownames(cellCounts) must be identical to clockAge sample names, including order.", call. = FALSE)
  }
  if (anyNA(x) || any(!is.finite(x))) stop("`cellCounts` must be finite.", call. = FALSE)
  x
}

#' Compute epigenetic age acceleration measures
#' @param clockAge Numeric DNAm age vector; names are sample identifiers.
#' @param chronAge Numeric chronological age vector aligned to `clockAge`.
#' @param cellCounts Optional sample-by-cell-type matrix for IEAA.
#' @param method Requested measures: DeltaAge, ResidualEAA, IEAA, EEAA.
#' @param extrinsicAge Optional precomputed extrinsic age index for EEAA.
#' @param reorder_covariates Reorder named covariates by sample identifier.
#' @param clock_id Optional clock identifier included in output.
#' @export
compute_eaa <- function(clockAge, chronAge, cellCounts = NULL,
                        method = c("DeltaAge", "ResidualEAA", "IEAA", "EEAA"),
                        extrinsicAge = NULL, reorder_covariates = FALSE,
                        clock_id = NA_character_) {
  z <- .validate_score_age_pair(clockAge, chronAge, "chronAge", reorder_covariates)
  allowed <- c("DeltaAge", "ResidualEAA", "IEAA", "EEAA")
  if (any(!method %in% allowed)) stop("Unknown EAA method.", call. = FALSE)
  out <- data.frame(
    sample_id = z$sampleNames, clock_id = as.character(clock_id)[1L],
    clockAge = unname(z$clockAge), chronAge = unname(z$age),
    DeltaAge = NA_real_, ResidualEAA = NA_real_, IEAA = NA_real_, EEAA = NA_real_,
    stringsAsFactors = FALSE
  )
  if ("DeltaAge" %in% method) out$DeltaAge <- z$clockAge - z$age
  if ("ResidualEAA" %in% method) {
    fit <- stats::lm(z$clockAge ~ z$age, na.action = stats::na.exclude)
    out$ResidualEAA <- stats::residuals(fit)
  }
  if ("IEAA" %in% method) {
    if (is.null(cellCounts)) {
      attr(out, "IEAA_status") <- "not_computed_cellCounts_required"
    } else {
      cells <- .validate_cell_counts(cellCounts, z$sampleNames, reorder_covariates)
      dat <- data.frame(clockAge = z$clockAge, chronAge = z$age, cells, check.names = FALSE)
      varying <- vapply(dat[, -(1:2), drop = FALSE], function(x) stats::sd(x) > 0, logical(1))
      dat <- dat[, c(TRUE, TRUE, varying), drop = FALSE]
      if (ncol(dat) <= 2L) stop("No varying cell-count columns are available for IEAA.", call. = FALSE)
      if (nrow(dat) <= ncol(dat) + 2L) {
        attr(out, "IEAA_status") <- "not_computed_insufficient_residual_degrees_of_freedom"
      } else {
        fit <- stats::lm(clockAge ~ ., data = dat, na.action = stats::na.exclude)
        out$IEAA <- stats::residuals(fit)
        attr(out, "IEAA_status") <- "cohort_residual_adjusted_for_cell_counts"
      }
    }
  }
  if ("EEAA" %in% method) {
    if (is.null(extrinsicAge)) {
      attr(out, "EEAA_status") <- "not_computed_extrinsicAge_required"
    } else {
      extrinsicAge <- .validate_age(extrinsicAge, z$sampleNames, "extrinsicAge",
                                    reorder_covariates, allowUnnamed = TRUE)
      fit <- stats::lm(extrinsicAge ~ z$age, na.action = stats::na.exclude)
      out$EEAA <- stats::residuals(fit)
      attr(out, "EEAA_status") <- "cohort_residual_of_declared_extrinsic_age_index"
    }
  }
  out
}

#' Compute gestational age acceleration
#' @param clockAge Numeric DNAm gestational age vector in weeks.
#' @param gestAge Numeric observed gestational age vector in weeks.
#' @param residual Also return residual gestational age acceleration.
#' @param reorder_covariates Reorder named age vector by sample ID.
#' @param clock_id Optional clock identifier.
#' @export
compute_gaa <- function(clockAge, gestAge, residual = TRUE,
                        reorder_covariates = FALSE, clock_id = NA_character_) {
  z <- .validate_score_age_pair(clockAge, gestAge, "gestAge", reorder_covariates)
  out <- data.frame(
    sample_id = z$sampleNames, clock_id = as.character(clock_id)[1L],
    clockAge = unname(z$clockAge), gestAge = unname(z$age),
    GAA = unname(z$clockAge - z$age), ResidualGAA = NA_real_, stringsAsFactors = FALSE
  )
  if (isTRUE(residual)) out$ResidualGAA <- stats::residuals(stats::lm(z$clockAge ~ z$age, na.action = stats::na.exclude))
  out
}
