#' Export aligned methylation, clock weights, and score matrices for EVG analysis
#'
#' Prepares a synchronized bundle of sample-by-probe methylation matrices (`B`),
#' probe-by-clock weight matrices (`W`), sample-by-clock score matrices (`scores`),
#' exposure vectors, covariates, and family/cluster identifiers for downstream
#' Exposure-Visibility Geometry (`evg`) analysis.
#'
#' @param betaM CpG-by-sample DNA methylation beta matrix (`P x N`).
#' @param clockNames Character vector of linear clock IDs to include in the weight
#'   and score matrices (e.g., `c("Horvath2013", "Hannum2013", "PedBE2019")`).
#' @param exposure Optional numeric exposure vector of length `N` (aligned with `colnames(betaM)`).
#' @param covariates Optional numeric matrix or data frame of covariates (`N x q`).
#' @param clusters Optional vector of family or cluster identifiers of length `N`.
#' @param reference_beta Optional independent CpG-by-sample reference beta matrix for `compute_clocks_v2()`.
#' @param out_dir Optional directory path. When supplied, writes `B.csv`, `W.csv`,
#'   `scores.csv`, and `sample_metadata.csv` for direct ingestion by Python `evg`.
#' @param resource_dir Optional directory containing clock weight CSV files.
#' @return A list containing:
#'   \itemize{
#'     \item `B`: `N x P_common` sample-by-probe methylation matrix.
#'     \item `W`: `P_common x K` probe-by-clock weight matrix aligned with columns of `B`.
#'     \item `intercepts`: Named numeric vector of clock intercepts (`K`).
#'     \item `scores`: `N x K` numeric matrix of computed clock scores.
#'     \item `exposure`: Numeric exposure vector (`N`) if supplied.
#'     \item `covariates`: Numeric covariate matrix (`N x q`) if supplied.
#'     \item `clusters`: Vector of cluster/family identifiers (`N`) if supplied.
#'     \item `sample_ids`: Character vector of sample IDs (`N`).
#'     \item `probe_ids`: Character vector of shared probe IDs (`P_common`).
#'     \item `clock_ids`: Character vector of exported linear clock IDs (`K`).
#'   }
#' @export
export_evg_inputs <- function(betaM,
                              clockNames = c("Horvath2013", "Hannum2013", "PhenoAge2018", "SkinBlood2018", "PedBE2019"),
                              exposure = NULL,
                              covariates = NULL,
                              clusters = NULL,
                              reference_beta = NULL,
                              out_dir = NULL,
                              resource_dir = getOption("MethylOmni.resource_dir")) {
  betaM <- .validate_beta_matrix(betaM)
  n_samples <- ncol(betaM)
  sample_ids <- colnames(betaM)

  cat_df <- clock_catalog()
  valid_clocks <- intersect(clockNames, cat_df$clock_id[cat_df$engine == "linear"])
  if (!length(valid_clocks)) {
    stop("At least one linear clock from clock_catalog() is required for export_evg_inputs().", call. = FALSE)
  }

  weight_list <- list()
  intercepts <- numeric(length(valid_clocks))
  names(intercepts) <- valid_clocks

  for (clk in valid_clocks) {
    sw <- .split_weights(load_clock_weights(clk, resource_dir = resource_dir))
    weight_list[[clk]] <- sw$weights
    intercepts[[clk]] <- sw$intercept
  }

  all_clock_probes <- unique(unlist(lapply(weight_list, names), use.names = FALSE))
  common_probes <- intersect(rownames(betaM), all_clock_probes)
  if (!length(common_probes)) {
    stop("No overlapping CpG probes between betaM and the requested clocks.", call. = FALSE)
  }

  # Construct P_common x K weight matrix aligned with common_probes
  W_mat <- matrix(0.0, nrow = length(common_probes), ncol = length(valid_clocks),
                  dimnames = list(common_probes, valid_clocks))
  for (clk in valid_clocks) {
    w_clk <- weight_list[[clk]]
    ov <- intersect(common_probes, names(w_clk))
    W_mat[ov, clk] <- as.numeric(w_clk[ov])
  }

  # Sample-by-probe matrix B (N x P_common) as expected by evg.make_piece()
  B_mat <- t(betaM[common_probes, , drop = FALSE])

  # Compute clock scores via compute_clocks_v2
  clk_res <- compute_clocks_v2(betaM, clockNames = valid_clocks,
                               reference_beta = reference_beta,
                               resource_dir = resource_dir)
  score_mat <- as.matrix(clk_res$scores[, valid_clocks, drop = FALSE])
  rownames(score_mat) <- sample_ids

  if (!is.null(exposure)) {
    exposure <- as.numeric(exposure)
    if (length(exposure) != n_samples) {
      stop("exposure length must equal ncol(betaM).", call. = FALSE)
    }
  }

  cov_mat <- NULL
  if (!is.null(covariates)) {
    cov_mat <- data.matrix(covariates)
    if (nrow(cov_mat) != n_samples) {
      stop("covariates nrow must equal ncol(betaM).", call. = FALSE)
    }
  }

  if (!is.null(clusters) && length(clusters) != n_samples) {
    stop("clusters length must equal ncol(betaM).", call. = FALSE)
  }

  bundle <- list(
    B = B_mat,
    W = W_mat,
    intercepts = intercepts,
    scores = score_mat,
    exposure = exposure,
    covariates = cov_mat,
    clusters = if (is.null(clusters)) NULL else as.character(clusters),
    sample_ids = sample_ids,
    probe_ids = common_probes,
    clock_ids = valid_clocks
  )

  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(B_mat, file = file.path(out_dir, "B.csv"), row.names = TRUE)
    utils::write.csv(W_mat, file = file.path(out_dir, "W.csv"), row.names = TRUE)
    utils::write.csv(score_mat, file = file.path(out_dir, "scores.csv"), row.names = TRUE)
    meta_df <- data.frame(sample_id = sample_ids, stringsAsFactors = FALSE)
    if (!is.null(exposure)) meta_df$exposure <- exposure
    if (!is.null(clusters)) meta_df$cluster_id <- as.character(clusters)
    if (!is.null(cov_mat)) meta_df <- cbind(meta_df, as.data.frame(cov_mat))
    utils::write.csv(meta_df, file = file.path(out_dir, "sample_metadata.csv"), row.names = FALSE)
  }

  bundle
}
