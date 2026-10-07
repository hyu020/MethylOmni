.required_probes_for_clock <- function(clock) {
  info <- clock_info(clock)
  if (info$engine[[1L]] %in% c("linear", "globalclock")) {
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
#' @param reference_id Stable identifier for the frozen reference source.
#' @param reference_sample_ids Optional sample identifiers used to construct the
#'   reference means. Any overlap with target samples is rejected.
#' @param reference_frozen_at Optional date or version at which the reference
#'   was frozen.
#' @return A list with `betaM`, clock-level `audit`, `added_probes`, and a
#'   sample/probe-level `filled_values` audit table.
#' @export
reference_impute_beta <- function(betaM, reference, clockNames = "all",
                                  max_impute_fraction = 0.25,
                                  allow_above = FALSE, fill_sample_na = TRUE,
                                  reference_id = "user_supplied_reference",
                                  reference_sample_ids = NULL,
                                  reference_frozen_at = NA_character_) {
  betaM <- .validate_beta_matrix(betaM)
  reference_id <- as.character(reference_id)[1L]
  if (is.na(reference_id) || !nzchar(reference_id)) {
    stop("`reference_id` must be a stable non-empty identifier.", call. = FALSE)
  }
  target_sample_ids <- colnames(betaM)
  if (!is.null(reference_sample_ids)) {
    reference_sample_ids <- unique(as.character(reference_sample_ids))
    if (anyNA(reference_sample_ids) || any(!nzchar(reference_sample_ids))) {
      stop("`reference_sample_ids` must be non-missing and non-empty.", call. = FALSE)
    }
    overlap <- intersect(target_sample_ids, reference_sample_ids)
    if (length(overlap)) {
      stop("Reference-target sample overlap detected: ",
           paste(overlap, collapse = ", "),
           ". Use an external frozen reference or leave-one-pair-out construction.",
           call. = FALSE)
    }
    independence <- "VERIFIED_NO_SAMPLE_ID_OVERLAP"
  } else {
    overlap <- character()
    independence <- "UNVERIFIED_REFERENCE_SAMPLE_IDS_NOT_PROVIDED"
  }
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
      clock_id = id, reference_id = reference_id,
      reference_frozen_at = as.character(reference_frozen_at)[1L],
      target_sample_count = length(target_sample_ids),
      reference_sample_count = if (is.null(reference_sample_ids)) NA_integer_ else length(reference_sample_ids),
      overlap_count = length(overlap), reference_independence = independence,
      required_probe_count = length(req),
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
                 filled_values = filled_values,
                 reference_provenance = data.frame(
                   reference_id = reference_id,
                   reference_frozen_at = as.character(reference_frozen_at)[1L],
                   target_sample_count = length(target_sample_ids),
                   reference_sample_count = if (is.null(reference_sample_ids)) NA_integer_ else length(reference_sample_ids),
                   overlap_count = length(overlap),
                   reference_independence = independence,
                   stringsAsFactors = FALSE)),
            class = "methylomni_imputation_result")
}
