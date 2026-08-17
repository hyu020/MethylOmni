.simplex_project <- function(v) {
  u <- sort(v, decreasing = TRUE)
  cssv <- cumsum(u) - 1
  rho <- max(which(u - cssv / seq_along(u) > 0))
  theta <- cssv[[rho]] / rho
  pmax(v - theta, 0)
}

.nnls_simplex <- function(A, b, maxit = 1000L, tol = 1e-9) {
  k <- ncol(A)
  x <- rep(1 / k, k)
  gram <- crossprod(A)
  rhs <- crossprod(A, b)
  step <- 1 / max(sum(abs(gram)), 1e-8)
  for (i in seq_len(maxit)) {
    next_x <- .simplex_project(x - step * as.numeric(gram %*% x - rhs))
    if (max(abs(next_x - x)) < tol) { x <- next_x; break }
    x <- next_x
  }
  x
}

.auto_reference <- function(tissue) {
  x <- tolower(as.character(tissue)[1L])
  if (grepl("cord|umbil", x)) return("cord_blood_houseman")
  if (grepl("placent", x)) return("placenta_planet_third_trimester")
  "adult_blood_epidish"
}

#' Estimate cell composition from bulk DNA methylation
#' @param betaM Numeric beta matrix with CpGs in rows and samples in columns.
#' @param reference_id `adult_blood_epidish`, `cord_blood_houseman`,
#'   `placenta_planet_third_trimester`, or `auto`.
#' @param tissue Tissue label used when `reference_id="auto"`.
#' @param reference_matrix Optional user-supplied CpG-by-cell-type matrix.
#' @param min_coverage Coverage below which an alert is returned.
#' @param maxit Maximum projected-gradient iterations.
#' @export
deconvolve_cells <- function(betaM, reference_id = "auto", tissue = NULL,
                             reference_matrix = NULL, min_coverage = 0.80,
                             maxit = 1000L) {
  betaM <- .validate_beta_matrix(betaM)
  if (identical(reference_id, "auto")) reference_id <- .auto_reference(tissue)
  if (is.null(reference_matrix)) {
    if (!requireNamespace("MethylOmniData", quietly = TRUE)) {
      stop("MethylOmniData is required for bundled reference matrices.", call. = FALSE)
    }
    path <- MethylOmniData::reference_resource_path(reference_id)
    if (!nzchar(path) || !file.exists(path)) stop("Unknown reference_id: ", reference_id, call. = FALSE)
    reference_matrix <- readRDS(path)
  }
  ref <- as.matrix(reference_matrix)
  if (!is.numeric(ref) || is.null(rownames(ref)) || is.null(colnames(ref))) {
    stop("`reference_matrix` must be numeric with CpG row names and cell-type column names.", call. = FALSE)
  }
  common <- intersect(rownames(ref), rownames(betaM))
  coverage <- length(common) / nrow(ref)
  if (length(common) < ncol(ref) + 2L) stop("Too few shared reference probes.", call. = FALSE)
  A <- ref[common, , drop = FALSE]
  prop <- matrix(NA_real_, nrow = ncol(betaM), ncol = ncol(A),
                 dimnames = list(colnames(betaM), colnames(A)))
  rmse <- rep(NA_real_, ncol(betaM))
  for (j in seq_len(ncol(betaM))) {
    b <- betaM[common, j]
    ok <- is.finite(b) & apply(A, 1, function(z) all(is.finite(z)))
    if (sum(ok) < ncol(A) + 2L) next
    prop[j, ] <- .nnls_simplex(A[ok, , drop = FALSE], b[ok], maxit = maxit)
    rmse[j] <- sqrt(mean((b[ok] - A[ok, , drop = FALSE] %*% prop[j, ])^2))
  }
  level <- if (coverage < min_coverage) "ALERT" else "PASS"
  structure(list(
    proportions = prop,
    qc = data.frame(sample_id = colnames(betaM), reference_id = reference_id,
                    probe_coverage = coverage, reconstruction_rmse = rmse,
                    traffic_light = level, stringsAsFactors = FALSE),
    reference_id = reference_id,
    method = "projected_nonnegative_least_squares_sum_to_one",
    coverage = coverage
  ), class = "methylomni_deconvolution_result")
}
