.required_probes_for_clock <- function(clock) {
  info <- clock_info(clock)
  if (info$engine[[1L]] == "linear") {
    return(names(.split_weights(load_clock_weights(clock))$weights))
  }
  .complex_required_probes(info)
}

#' Reference-based missing-probe imputation with an explicit audit trail
#'
#' Adds structurally absent CpGs only when a named reference mean is available
#' and the clock-specific missing fraction is within the requested boundary.
#' The returned audit table must be retained with downstream results.
#'
#' @param betaM Numeric beta matrix with CpGs in rows and samples in columns.
#' @param reference Named numeric vector of reference beta means, or a two-column
#'   data frame whose first column is CpG and second column is the mean.
#' @param clockNames Clock identifiers, or `"all"`.
#' @param max_impute_fraction Maximum structurally absent fraction allowed per clock.
#' @param allow_above Logical; permit research-only imputation above the boundary.
#' @param fill_sample_na Logical; also replace sporadic non-finite values when a
#'   reference value exists.
#' @return A list with `betaM`, clock-level `audit`, `added_probes`, and a
#'   sample/probe-level `filled_values` audit table.
#' @export
reference_impute_beta <- function(betaM, reference, clockNames = "all",
                                  max_impute_fraction = 0.25,
                                  allow_above = FALSE, fill_sample_na = TRUE) {
  betaM <- .validate_beta_matrix(betaM)
  if (is.data.frame(reference)) {
    if (ncol(reference) < 2L) stop("reference data frame needs CpG and mean columns.", call. = FALSE)
    reference <- setNames(as.numeric(reference[[2L]]), as.character(reference[[1L]]))
  }
  if (!is.numeric(reference) || is.null(names(reference)) || any(!nzchar(names(reference)))) {
    stop("reference must be a named numeric vector or a two-column data frame.", call. = FALSE)
  }
  if (anyDuplicated(names(reference))) stop("reference CpG names must be unique.", call. = FALSE)
  if (!is.numeric(max_impute_fraction) || length(max_impute_fraction) != 1L ||
      !is.finite(max_impute_fraction) || max_impute_fraction < 0 || max_impute_fraction > 1) {
    stop("max_impute_fraction must be in [0,1].", call. = FALSE)
  }
  if (length(clockNames) == 1L && clockNames == "all") clockNames <- clock_catalog()$clock_id
  bad <- setdiff(clockNames, clock_catalog()$clock_id)
  if (length(bad)) stop("Unknown clock(s): ", paste(bad, collapse = ", "), call. = FALSE)

  required <- setNames(lapply(clockNames, .required_probes_for_clock), clockNames)
  audit <- lapply(clockNames, function(id) {
    req <- required[[id]]; missing <- setdiff(req, rownames(betaM))
    available <- missing[is.finite(reference[missing])]
    fraction <- length(missing) / length(req)
    complete_reference <- length(available) == length(missing)
    within <- fraction <= max_impute_fraction
    eligible <- complete_reference && (within || isTRUE(allow_above))
    data.frame(
      clock_id = id, required_probe_count = length(req),
      structurally_missing_count = length(missing), missing_fraction = fraction,
      reference_available_count = length(available), complete_reference = complete_reference,
      threshold = max_impute_fraction, above_threshold = !within,
      imputation_allowed = eligible,
      decision = if (eligible && within) "PASS_REFERENCE_IMPUTATION" else
        if (eligible) "WARNING_RESEARCH_ONLY_ABOVE_THRESHOLD" else "ALERT_NOT_IMPUTED",
      stringsAsFactors = FALSE
    )
  })
  audit <- do.call(rbind, audit); rownames(audit) <- NULL
  allowed <- audit$clock_id[audit$imputation_allowed]
  add <- unique(unlist(lapply(required[allowed], function(req) setdiff(req, rownames(betaM)))))
  add <- add[is.finite(reference[add])]
  if (length(add)) {
    new_rows <- matrix(reference[add], nrow = length(add), ncol = ncol(betaM),
                       dimnames = list(add, colnames(betaM)))
    betaM <- rbind(betaM, new_rows)
  }
  filled_values <- data.frame(
    sample_id = character(), probe = character(), reference_value = numeric(),
    stringsAsFactors = FALSE
  )
  eligible_probes <- unique(unlist(required[allowed], use.names = FALSE))
  if (isTRUE(fill_sample_na) && length(eligible_probes) && any(!is.finite(betaM))) {
    target_rows <- rownames(betaM) %in% eligible_probes
    idx <- which(!is.finite(betaM) & target_rows, arr.ind = TRUE)
    fill <- reference[rownames(betaM)[idx[, 1L]]]
    usable <- is.finite(fill)
    if (any(usable)) {
      use_idx <- idx[usable, , drop = FALSE]
      filled_values <- data.frame(
        sample_id = colnames(betaM)[use_idx[, 2L]],
        probe = rownames(betaM)[use_idx[, 1L]],
        reference_value = unname(fill[usable]),
        stringsAsFactors = FALSE
      )
      betaM[use_idx] <- fill[usable]
    }
  }
  structure(list(betaM = betaM, audit = audit, added_probes = add,
                 filled_values = filled_values),
            class = "methylomni_imputation_result")
}
