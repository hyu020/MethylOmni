.validate_score_age_pair <- function(clockAge, age, ageName = "chronAge",
                                     reorder = FALSE) {
  if (!is.numeric(clockAge) || !length(clockAge) || any(is.infinite(clockAge))) {
    stop("`clockAge` must be a non-empty numeric vector containing no infinite values.", call. = FALSE)
  }
  sampleNames <- names(clockAge)
  if (is.null(sampleNames)) sampleNames <- paste0("sample_", seq_along(clockAge))
  names(clockAge) <- sampleNames
  age <- .validate_age(age, sampleNames, ageName, reorder = reorder,
                       allowUnnamed = TRUE, allowMissing = TRUE)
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
  if (any(is.infinite(x))) stop("`cellCounts` must not contain infinite values.", call. = FALSE)
  x
}

.residual_measure <- function(outcome, age, minimum_complete = 3L) {
  ok <- is.finite(outcome) & is.finite(age)
  result <- rep(NA_real_, length(outcome))
  status <- rep("NOT_COMPUTABLE_MISSING_CLOCK_OR_AGE", length(outcome))
  if (sum(ok) < minimum_complete || stats::sd(age[ok]) == 0) {
    status[ok] <- "NOT_COMPUTABLE_INSUFFICIENT_COMPLETE_CASES"
    return(list(value = result, status = status))
  }
  fit <- stats::lm(outcome[ok] ~ age[ok])
  result[ok] <- stats::residuals(fit)
  status[ok] <- "COMPUTED_COHORT_RESIDUAL"
  list(value = result, status = status)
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
  method <- unique(method)
  n <- length(z$sampleNames)
  out <- data.frame(
    sample_id = z$sampleNames, clock_id = as.character(clock_id)[1L],
    clockAge = unname(z$clockAge), chronAge = unname(z$age),
    DeltaAge = NA_real_, ResidualEAA = NA_real_, IEAA = NA_real_, EEAA = NA_real_,
    DeltaAge_status = "NOT_REQUESTED", ResidualEAA_status = "NOT_REQUESTED",
    IEAA_status = "NOT_REQUESTED", EEAA_status = "NOT_REQUESTED",
    eaa_contract_version = "v0.3.0", stringsAsFactors = FALSE
  )
  pair_ok <- is.finite(z$clockAge) & is.finite(z$age)
  if ("DeltaAge" %in% method) {
    out$DeltaAge[pair_ok] <- z$clockAge[pair_ok] - z$age[pair_ok]
    out$DeltaAge_status <- ifelse(pair_ok, "COMPUTED_DIFFERENCE",
                                  "NOT_COMPUTABLE_MISSING_CLOCK_OR_AGE")
  }
  if ("ResidualEAA" %in% method) {
    residual <- .residual_measure(z$clockAge, z$age)
    out$ResidualEAA <- residual$value
    out$ResidualEAA_status <- residual$status
  }
  if ("IEAA" %in% method) {
    if (is.null(cellCounts)) {
      out$IEAA_status <- "NOT_COMPUTABLE_CELL_COUNTS_REQUIRED"
    } else {
      cells <- .validate_cell_counts(cellCounts, z$sampleNames, reorder_covariates)
      complete <- pair_ok & apply(cells, 1L, function(x) all(is.finite(x)))
      varying <- if (sum(complete) > 1L) {
        vapply(seq_len(ncol(cells)), function(j) stats::sd(cells[complete, j]) > 0, logical(1))
      } else rep(FALSE, ncol(cells))
      parameter_count <- 2L + sum(varying)
      out$IEAA_status <- ifelse(complete,
        "NOT_COMPUTABLE_INSUFFICIENT_RESIDUAL_DEGREES_OF_FREEDOM",
        "NOT_COMPUTABLE_MISSING_CLOCK_AGE_OR_CELLS")
      if (any(varying) && sum(complete) > parameter_count + 2L) {
        dat <- data.frame(clockAge = z$clockAge[complete], chronAge = z$age[complete],
                          cells[complete, varying, drop = FALSE], check.names = FALSE)
        fit <- stats::lm(clockAge ~ ., data = dat)
        out$IEAA[complete] <- stats::residuals(fit)
        out$IEAA_status[complete] <- "COMPUTED_COHORT_RESIDUAL_ADJUSTED_FOR_CELLS"
      } else if (!any(varying)) {
        out$IEAA_status[complete] <- "NOT_COMPUTABLE_NO_VARYING_CELL_COUNTS"
      }
    }
  }
  if ("EEAA" %in% method) {
    if (is.null(extrinsicAge)) {
      out$EEAA_status <- "NOT_COMPUTABLE_EXTRINSIC_AGE_REQUIRED"
    } else {
      extrinsicAge <- .validate_age(extrinsicAge, z$sampleNames, "extrinsicAge",
                                    reorder_covariates, allowUnnamed = TRUE,
                                    allowMissing = TRUE)
      residual <- .residual_measure(extrinsicAge, z$age)
      out$EEAA <- residual$value
      out$EEAA_status <- ifelse(
        residual$status == "COMPUTED_COHORT_RESIDUAL",
        "COMPUTED_RESIDUAL_OF_DECLARED_EXTRINSIC_INDEX",
        sub("CLOCK_OR_AGE", "EXTRINSIC_OR_CHRONOLOGICAL_AGE", residual$status, fixed = TRUE)
      )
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
  pair_ok <- is.finite(z$clockAge) & is.finite(z$age)
  out <- data.frame(
    sample_id = z$sampleNames, clock_id = as.character(clock_id)[1L],
    clockAge = unname(z$clockAge), gestAge = unname(z$age),
    GAA = NA_real_, ResidualGAA = NA_real_,
    GAA_status = ifelse(pair_ok, "COMPUTED_DIFFERENCE",
                        "NOT_COMPUTABLE_MISSING_CLOCK_OR_GESTATIONAL_AGE"),
    ResidualGAA_status = "NOT_REQUESTED",
    eaa_contract_version = "v0.3.0", stringsAsFactors = FALSE
  )
  out$GAA[pair_ok] <- z$clockAge[pair_ok] - z$age[pair_ok]
  if (isTRUE(residual)) {
    fit <- .residual_measure(z$clockAge, z$age)
    out$ResidualGAA <- fit$value
    out$ResidualGAA_status <- sub("CLOCK_OR_AGE", "CLOCK_OR_GESTATIONAL_AGE",
                                  fit$status, fixed = TRUE)
  }
  out
}
