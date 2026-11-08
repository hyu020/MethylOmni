#' Export clock scores and complete linear-clock inputs for EVG
#'
#' Named inputs are matched by sample ID; unnamed inputs are positional.
#' Required missing probes remain NA columns with their original weights.
#' Native scores may include imputation or inverse links: B %*% W is not
#' generally the native score. Consult clock_metadata before linear analysis.
#'
#' @param betaM CpG-by-sample numeric beta matrix with unique identifiers.
#' @param clockNames Unique clock IDs from clock_catalog().
#' @param exposure Optional numeric exposure, named by sample ID or positional.
#' @param covariates Optional numeric covariates with sample row names or positional rows.
#' @param clusters Optional family IDs, named by sample ID or positional.
#' @param reference_beta Optional independent reference for CABRP.
#' @param out_dir Optional new directory for CSV matrices, masks and metadata.
#' @param resource_dir Optional coefficient resource directory.
#' @param mode "both", "scores", or "linear". Scores mode supports nonlinear clocks;
#'   linear mode requires linear clocks; both includes scores and available linear weights.
#' @param ... Additional arguments passed to compute_clocks_v2().
#' @return A list with scores, B, W, intercepts, missing_mask, platform_missing,
#'   clock_metadata, exposure, covariates, clusters and their IDs.
#'   B and W are NULL in scores mode; W columns contain only linear clocks.
#' @export
export_evg_inputs <- function(betaM,
    clockNames = c("Horvath2013", "Hannum2013", "PhenoAge2018", "SkinBlood2018", "PedBE2019"),
    exposure = NULL, covariates = NULL, clusters = NULL, reference_beta = NULL,
    out_dir = NULL, resource_dir = getOption("MethylOmni.resource_dir"),
    mode = c("both", "scores", "linear"), ...) {
  mode <- match.arg(mode)
  betaM <- .validate_beta_matrix(betaM)
  sample_ids <- colnames(betaM)
  n <- length(sample_ids)
  align_vector <- function(value, label) {
    if (is.null(value)) return(NULL)
    if (length(value) != n) stop(label, " must have one value per sample.", call. = FALSE)
    ids <- names(value)
    if (!is.null(ids)) {
      if (anyNA(ids) || anyDuplicated(ids) || !setequal(ids, sample_ids))
        stop(label, " names must match the unique sample IDs.", call. = FALSE)
      value <- value[match(sample_ids, ids)]
    }
    value
  }
  exposure <- align_vector(exposure, "exposure")
  if (!is.null(exposure) && !is.numeric(exposure)) stop("exposure must be numeric.", call. = FALSE)
  clusters <- align_vector(clusters, "clusters")
  if (!is.null(clusters) && anyNA(clusters)) stop("clusters must not contain missing IDs.", call. = FALSE)
  cov_mat <- NULL
  if (!is.null(covariates)) {
    if (nrow(covariates) != n) stop("covariates must have one row per sample.", call. = FALSE)
    ids <- rownames(covariates)
    default_rows <- is.data.frame(covariates) && identical(ids, as.character(seq_len(n)))
    if (!is.null(ids) && (!default_rows || setequal(ids, sample_ids))) {
      if (anyNA(ids) || anyDuplicated(ids) || !setequal(ids, sample_ids))
        stop("covariate row names must match the unique sample IDs.", call. = FALSE)
      covariates <- covariates[match(sample_ids, ids), , drop = FALSE]
    }
    if (is.data.frame(covariates) && !all(vapply(covariates, is.numeric, logical(1))))
      stop("Encode categorical covariates with model.matrix() before export.", call. = FALSE)
    cov_mat <- as.matrix(covariates)
    if (!is.numeric(cov_mat)) stop("covariates must be numeric.", call. = FALSE)
    if (is.null(colnames(cov_mat))) colnames(cov_mat) <- paste0("Z", seq_len(ncol(cov_mat)))
    if (anyDuplicated(colnames(cov_mat))) stop("Covariate names must be unique.", call. = FALSE)
    rownames(cov_mat) <- sample_ids
  }
  catalog <- clock_catalog()
  if (identical(clockNames, "all")) clockNames <- catalog$clock_id
  if (!length(clockNames) || anyDuplicated(clockNames) || any(!clockNames %in% catalog$clock_id))
    stop("Supply unique clock IDs from clock_catalog().", call. = FALSE)
  cm <- catalog[match(clockNames, catalog$clock_id), , drop = FALSE]
  linear_engine <- cm$engine %in% c("linear", "globalclock")
  linear_ids <- cm$clock_id[linear_engine]
  if (mode == "linear" && length(linear_ids) != length(clockNames))
    stop("Use mode='scores' or 'both' for nonlinear clocks.", call. = FALSE)
  transforms <- if ("transform" %in% names(cm)) as.character(cm$transform) else rep("unspecified", nrow(cm))
  clock_metadata <- data.frame(clock_id = clockNames, engine = cm$engine,
    output_transform = transforms,
    weight_space = ifelse(!linear_engine, "not_applicable",
      ifelse(transforms == "sample_zscore", "sample_standardized_beta", "beta_linear_predictor")),
    score_space = "native_output", stringsAsFactors = FALSE)
  B <- W <- missing_mask <- NULL
  probe_ids <- character()
  intercepts <- numeric()
  platform_missing <- logical()
  if (mode != "scores" && length(linear_ids)) {
    weights <- lapply(linear_ids, function(id) .split_weights(load_clock_weights(id, resource_dir = resource_dir)))
    names(weights) <- linear_ids
    probe_ids <- unique(unlist(lapply(weights, function(z) names(z$weights)), use.names = FALSE))
    W <- matrix(0, length(probe_ids), length(linear_ids), dimnames = list(probe_ids, linear_ids))
    intercepts <- setNames(vapply(weights, function(z) as.numeric(z$intercept), numeric(1)), linear_ids)
    for (id in linear_ids) W[names(weights[[id]]$weights), id] <- weights[[id]]$weights
    B <- matrix(NA_real_, n, length(probe_ids), dimnames = list(sample_ids, probe_ids))
    present <- intersect(probe_ids, rownames(betaM))
    B[, present] <- t(betaM[present, , drop = FALSE])
    missing_mask <- !is.finite(B)
    platform_missing <- setNames(!probe_ids %in% rownames(betaM), probe_ids)
  }
  fit <- compute_clocks_v2(betaM, clockNames = clockNames, reference_beta = reference_beta,
                          resource_dir = resource_dir, ...)
  if (anyDuplicated(fit$scores$sample_id) || !setequal(fit$scores$sample_id, sample_ids))
    stop("Clock score sample IDs do not match betaM.", call. = FALSE)
  scores <- as.matrix(fit$scores[match(sample_ids, fit$scores$sample_id), clockNames, drop = FALSE])
  rownames(scores) <- sample_ids
  bundle <- list(B = B, W = W, intercepts = intercepts, scores = scores,
    missing_mask = missing_mask, platform_missing = platform_missing,
    clock_metadata = clock_metadata, exposure = exposure, covariates = cov_mat,
    clusters = if (is.null(clusters)) NULL else as.character(clusters),
    sample_ids = sample_ids, probe_ids = probe_ids, clock_ids = clockNames,
    weight_clock_ids = if (is.null(W)) character() else colnames(W),
    score_failures = fit$failures, mode = mode)
  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    payload <- c("B.csv", "W.csv", "scores.csv", "missing_mask.csv", "probe_metadata.csv",
                 "intercepts.csv", "clock_metadata.csv", "sample_metadata.csv", "bundle_metadata.csv")
    if (any(file.exists(file.path(out_dir, payload))))
      stop("Export directory already contains an EVG bundle; choose a new directory.", call. = FALSE)
    write_matrix <- function(x, name) utils::write.csv(x, file.path(out_dir, name), row.names = TRUE, na = "NA")
    write_matrix(scores, "scores.csv")
    if (!is.null(B)) {
      write_matrix(B, "B.csv")
      write_matrix(W, "W.csv")
      write_matrix(missing_mask, "missing_mask.csv")
      utils::write.csv(data.frame(probe_id = probe_ids, platform_missing = unname(platform_missing)),
                      file.path(out_dir, "probe_metadata.csv"), row.names = FALSE)
      utils::write.csv(data.frame(clock_id = names(intercepts), intercept = unname(intercepts)),
                      file.path(out_dir, "intercepts.csv"), row.names = FALSE)
    }
    utils::write.csv(clock_metadata, file.path(out_dir, "clock_metadata.csv"), row.names = FALSE)
    meta <- data.frame(sample_id = sample_ids, stringsAsFactors = FALSE)
    if (!is.null(exposure)) meta$exposure <- as.numeric(exposure)
    if (!is.null(clusters)) meta$cluster_id <- as.character(clusters)
    if (!is.null(cov_mat)) {
      cov_export <- as.data.frame(cov_mat)
      names(cov_export) <- paste0("covariate_", names(cov_export))
      meta <- cbind(meta, cov_export)
    }
    utils::write.csv(meta, file.path(out_dir, "sample_metadata.csv"), row.names = FALSE)
    utils::write.csv(data.frame(key = c("format_version", "mode", "matrix_orientation"),
      value = c("1", mode, "sample_by_feature")), file.path(out_dir, "bundle_metadata.csv"), row.names = FALSE)
  }
  bundle
}
