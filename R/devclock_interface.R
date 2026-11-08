#' Reference-conditioned clock scoring with explicit CABRP uncertainty
#'
#' @param betaM CpG-by-sample DNA methylation beta matrix.
#' @param clock Clock identifier from `clock_catalog()`.
#' @param reference_beta Optional independent CpG-by-sample reference beta matrix.
#' @param ref_mean Optional named vector of reference probe means.
#' @param ref_cov Optional numeric reference probe covariance matrix.
#' @param resource_dir Optional directory containing coefficient CSV files.
#' @param ... Additional arguments passed to `compute_clock()`.
#' @return A clock result list augmented with `score_variance`, `native_score`,
#'   `cabrp_qc`, `cabrp_diagnostics`, and `evidence_status`.
#' @export
compute_clock_v2 <- function(betaM, clock, reference_beta = NULL, ref_mean = NULL,
                             ref_cov = NULL, resource_dir = getOption("MethylOmni.resource_dir"), ...) {
  betaM <- .validate_beta_matrix(betaM)
  info <- clock_info(clock)
  native <- compute_clock(betaM, clock, resource_dir = resource_dir, ...)
  native$devclock_version <- devclock_version
  native$evidence_status <- "native_engine_retained"
  if (info$engine != "linear") {
    native$evidence_status <- "native_nonlinear_engine; no_linear_CABRP_substitution"
    return(native)
  }
  sw <- .split_weights(load_clock_weights(clock, resource_dir))
  w <- sw$weights
  if (length(w) > 5000L) {
    native$evidence_status <- "native_large_linear; use_documented_Python_low_rank_adapter"
    return(native)
  }
  if (is.null(reference_beta) && (is.null(ref_mean) || is.null(ref_cov))) {
    native$evidence_status <- "native_only; independent_reference_not_supplied"
    return(native)
  }
  x <- betaM
  if (info$transform == "sample_zscore") {
    mu <- colMeans(x, na.rm = TRUE)
    ss <- apply(x, 2, stats::sd, na.rm = TRUE)
    x <- sweep(sweep(x, 2, mu, "-"), 2, ss, "/")
  }
  if (!is.null(reference_beta)) {
    rr <- .validate_beta_matrix(reference_beta)
    if (length(intersect(colnames(betaM), colnames(rr)))) {
      stop("Reference and test sample IDs overlap; provide an independent or held-out reference.", call. = FALSE)
    }
    if (info$transform == "sample_zscore") {
      rr <- sweep(sweep(rr, 2, colMeans(rr, na.rm = TRUE), "-"), 2, apply(rr, 2, stats::sd, na.rm = TRUE), "/")
    }
    aligned <- matrix(NA_real_, length(w), ncol(rr), dimnames = list(names(w), colnames(rr)))
    common <- intersect(names(w), rownames(rr))
    aligned[common, ] <- rr[common, , drop = FALSE]
    ref_mean <- rowMeans(aligned, na.rm = TRUE)
    if (any(!is.finite(ref_mean))) {
      native$evidence_status <- "native_only; unsupported_required_reference_probes"
      return(native)
    }
    for (j in seq_len(nrow(aligned))) aligned[j, !is.finite(aligned[j, ])] <- ref_mean[j]
    S <- stats::cov(t(aligned))
    ref_cov <- 0.85 * S + 0.15 * diag(pmax(diag(S), 1e-8), nrow(S))
    dimnames(ref_cov) <- list(names(w), names(w))
  }
  out <- cabrp_clock_score(x, w, sw$intercept, ref_mean, ref_cov)
  moments <- posterior_output_moments(out$scores$cabrp_score, out$scores$cabrp_var, info$transform)
  native$native_score <- native$score
  native$score <- stats::setNames(moments$mean, colnames(betaM))
  native$score_variance <- stats::setNames(moments$variance, colnames(betaM))
  native$raw_score <- stats::setNames(out$scores$cabrp_score, colnames(betaM))
  native$cabrp_qc <- out$scores
  native$cabrp_diagnostics <- out$diagnostics
  native$evidence_status <- "reference_conditioned_prediction; conditional_variance_excludes_reference_estimation"
  native$eaa <- data.frame()
  native
}

#' Compute multiple clocks with reference-conditioned CABRP scoring and fault isolation
#'
#' @param betaM CpG-by-sample DNA methylation beta matrix.
#' @param clockNames Character vector of clock IDs or `"all"`.
#' @param reference_beta Optional independent CpG-by-sample reference beta matrix.
#' @param ... Additional arguments passed to `compute_clock_v2()`.
#' @return A list with `scores`, `results`, `failures`, `status`, and `devclock_version`.
#' @export
compute_clocks_v2 <- function(betaM, clockNames = "all", reference_beta = NULL, ...) {
  betaM <- .validate_beta_matrix(betaM)
  if (identical(clockNames, "all")) clockNames <- clock_catalog()$clock_id
  results <- list()
  failures <- list()
  scores <- data.frame(sample_id = colnames(betaM), stringsAsFactors = FALSE)
  for (clock in clockNames) {
    ans <- tryCatch(compute_clock_v2(betaM, clock, reference_beta = reference_beta, ...), error = function(e) e)
    if (inherits(ans, "error")) {
      failures[[length(failures) + 1L]] <- data.frame(
        clock_id = clock,
        reason = conditionMessage(ans),
        evidence_status = "local_resource_or_model_failure",
        stringsAsFactors = FALSE
      )
      scores[[clock]] <- NA_real_
    } else {
      results[[clock]] <- ans
      scores[[clock]] <- unname(ans$score)
    }
  }
  list(
    scores = scores,
    results = results,
    failures = if (length(failures)) do.call(rbind, failures) else data.frame(),
    status = if (length(failures)) "completed_with_failures" else "completed",
    devclock_version = devclock_version
  )
}
