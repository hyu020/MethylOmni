# DEVCLOCK 2.0.2 core algorithms integrated into MethylOmni.
# Conditional Gaussian score variance returned by cabrp_clock_score() reflects
# missing-probe conditional uncertainty under the supplied reference parameters.

devclock_version <- "2.0.2"

horvath_link <- function(age, adult_age = 20) {
  out <- rep(NA_real_, length(age))
  ii <- is.finite(age) & age > -1
  young <- ii & age < adult_age
  old <- ii & !young
  out[young] <- log((age[young] + 1) / (adult_age + 1))
  out[old] <- (age[old] - adult_age) / (adult_age + 1)
  out
}

horvath_inverse <- function(eta, adult_age = 20) {
  out <- eta
  ii <- eta < 0
  out[ii] <- (adult_age + 1) * exp(eta[ii]) - 1
  out[!ii] <- (adult_age + 1) * eta[!ii] + adult_age
  out
}

#' Covariance-Anchored Bayesian Ridge Projection (CABRP) clock score
#'
#' @param beta_mat CpG-by-sample beta matrix.
#' @param weights Named numeric vector of clock weights.
#' @param intercept Numeric clock intercept.
#' @param ref_mean Named numeric vector of independent reference probe means.
#' @param ref_cov Numeric reference covariance matrix across clock probes.
#' @param ridge_lambda Numeric diagonal shrinkage parameter.
#' @param dwr_max_missing_weight Maximum missing weight fraction for DWR retention.
#' @param dwr_max_missing_fraction Maximum missing probe fraction for DWR retention.
#' @return A list with `scores` data frame and `diagnostics` list.
#' @export
cabrp_clock_score <- function(beta_mat, weights, intercept = 0, ref_mean = NULL,
                              ref_cov = NULL, ridge_lambda = 0.15,
                              dwr_max_missing_weight = 0.15,
                              dwr_max_missing_fraction = 0.20) {
  if (is.null(names(weights)) || anyDuplicated(names(weights))) {
    stop("Unique named weights required.", call. = FALSE)
  }
  p <- length(weights)
  n <- ncol(beta_mat)
  w <- as.numeric(weights)
  X <- matrix(NA_real_, p, n, dimnames = list(names(weights), colnames(beta_mat)))
  common <- intersect(names(weights), rownames(beta_mat))
  X[common, ] <- beta_mat[common, , drop = FALSE]
  if (is.null(ref_mean) || is.null(ref_cov)) {
    stop("Explicit independent or held-out ref_mean and ref_cov required.", call. = FALSE)
  }
  mu <- if (!is.null(names(ref_mean))) ref_mean[names(weights)] else as.numeric(ref_mean)
  if (any(!is.finite(mu))) {
    stop("Unsupported reference means; use a labelled alternative.", call. = FALSE)
  }
  S <- if (!is.null(rownames(ref_cov))) ref_cov[names(weights), names(weights), drop = FALSE] else ref_cov
  Q <- chol2inv(chol(S))
  obs <- is.finite(X)
  dev <- X - mu
  dev[!obs] <- 0
  total <- sum(abs(w))
  ow <- as.numeric(crossprod(abs(w), obs))
  frac <- 1 - ow / total
  keep <- frac <= dwr_max_missing_weight + 1e-12 &
    (1 - colMeans(obs)) <= dwr_max_missing_fraction + 1e-12 & ow > 0
  scale <- ifelse(ow > 0, total / ow, 0)
  anchor <- intercept + sum(w * mu)
  raw <- X
  raw[!obs] <- 0
  dwr <- intercept + scale * as.numeric(crossprod(w, raw))
  dwr[!keep] <- NA_real_
  centered <- anchor + scale * as.numeric(crossprod(w, dev))
  centered[!keep] <- NA_real_
  meanscore <- anchor + as.numeric(crossprod(w, dev))
  score <- meanscore
  variance <- numeric(n)
  qd <- Q %*% dev
  for (i in seq_len(n)) {
    m <- which(!obs[, i])
    if (!length(m)) next
    if (length(m) == p) {
      score[i] <- anchor
      variance[i] <- as.numeric(crossprod(w, S %*% w))
      next
    }
    z <- solve(Q[m, m, drop = FALSE], w[m])
    score[i] <- score[i] - sum(z * qd[m, i])
    variance[i] <- max(0, sum(w[m] * z))
  }
  e0 <- sum((w * mu)^2)
  e1 <- sum(w * w * diag(S))
  list(
    scores = data.frame(
      sample_id = if (is.null(colnames(X))) as.character(seq_len(n)) else colnames(X),
      dwr_score = dwr,
      dwr_centered_score = centered,
      mean_imputed_score = meanscore,
      cabrp_score = score,
      cabrp_se = sqrt(variance),
      cabrp_var = variance,
      missing_weight_frac = frac,
      dwr_retained = keep,
      informative = colSums(obs) > 0,
      stringsAsFactors = FALSE
    ),
    diagnostics = list(
      mean_shift_energy = e0,
      bio_var_energy = e1,
      instability_amplification_ratio = e0 / e1,
      covariance_method = "supplied_or_fixed_diagonal_shrinkage"
    )
  )
}

.slope <- function(y, a, z = NULL) {
  X <- cbind(1, a, z)
  ok <- is.finite(y) & apply(X, 1, function(x) all(is.finite(x)))
  X <- X[ok, , drop = FALSE]
  y <- y[ok]
  n <- length(y)
  if (n < ncol(X) + 3 || qr(X)$rank < ncol(X)) stop("Insufficient estimable design", call. = FALSE)
  B <- solve(crossprod(X))
  cf <- as.numeric(B %*% crossprod(X, y))
  e <- y - as.numeric(X %*% cf)
  h <- rowSums((X %*% B) * X)
  u <- e / pmax(1 - h, 1e-8)
  V <- B %*% crossprod(X * u) %*% B
  list(beta = cf[2], se = sqrt(V[2, 2]), coef = cf, vcov = V, n = n, df = n - ncol(X))
}

decompose_probe_loss_slope <- function(full_scores, dwr_scores, dwr_centered_scores,
                                       cabrp_scores, exposure, covariates = NULL) {
  ok <- is.finite(full_scores) & is.finite(exposure)
  if (!is.null(covariates)) ok <- ok & stats::complete.cases(covariates)
  ret <- ok & is.finite(dwr_scores) & is.finite(dwr_centered_scores)
  fit <- function(y, idx) {
    .slope(y[idx], exposure[idx], if (is.null(covariates)) NULL else as.matrix(covariates)[idx, , drop = FALSE])
  }
  b <- fit(full_scores, ok)
  cok <- ok & is.finite(cabrp_scores)
  out <- list(
    retained_fraction = sum(ret) / sum(ok),
    delta_total_dwr_se = NA_real_,
    delta_mean_shift_se = NA_real_,
    delta_projection_se = NA_real_,
    delta_selection_se = NA_real_,
    delta_cabrp_total_se = (fit(cabrp_scores, cok)$beta - fit(full_scores, cok)$beta) / b$se
  )
  if (sum(ret) >= 10) {
    f <- fit(full_scores, ret)$beta
    d <- fit(dwr_scores, ret)$beta
    c <- fit(dwr_centered_scores, ret)$beta
    out$delta_total_dwr_se <- (d - b$beta) / b$se
    out$delta_mean_shift_se <- (d - c) / b$se
    out$delta_projection_se <- (c - f) / b$se
    out$delta_selection_se <- (f - b$beta) / b$se
  }
  out
}

domain_shift_calibration_analysis <- function(clock_pred, ref_age, exposure,
                                              clock_type = "linear_ga",
                                              adult_age_thresh = 20,
                                              covariates = NULL) {
  ok <- stats::complete.cases(cbind(clock_pred, ref_age, exposure, covariates))
  y <- clock_pred[ok]
  g <- ref_age[ok]
  a <- exposure[ok]
  z <- if (is.null(covariates)) NULL else as.matrix(covariates)[ok, , drop = FALSE]
  naive <- .slope(y - g, a, z)
  cond <- .slope(y, a, cbind(g, z))
  gamma <- .slope(g, a, z)$beta
  cal <- stats::coef(stats::lm(y ~ g))
  predicted <- (cond$coef[3] - 1) * gamma
  out <- list(
    calibration_intercept = unname(cal[1]),
    calibration_slope = unname(cal[2]),
    conditional_age_slope = cond$coef[3],
    proportional_bias = unname(cal[2] - 1),
    analytical_naive_aa_bias = predicted,
    empirical_naive_aa_bias = naive$beta - cond$beta,
    omitted_slope_identity_error = naive$beta - cond$beta - predicted,
    naive_aa_estimate = naive$beta,
    calibrated_cond_estimate = cond$beta
  )
  if (clock_type == "horvath_nonlinear") {
    out$ills_latent_result <- .slope(horvath_link(y, adult_age_thresh), a, cbind(g, z))
  }
  out
}

posterior_output_moments <- function(mean, variance, transform = "identity") {
  m <- mean
  v <- pmax(variance, 0)
  if (transform == "divide_7") return(list(mean = m / 7, variance = v / 49))
  if (!transform %in% c("anti_trafo", "anti_trafo_divide_12")) return(list(mean = m, variance = v))
  out <- horvath_inverse(m)
  ov <- numeric(length(v))
  ii <- v > 1e-14
  mm <- m[ii]
  vv <- v[ii]
  s <- sqrt(vv)
  pp <- stats::pnorm(mm / s)
  pn <- 1 - pp
  phi <- stats::dnorm(mm / s)
  ep <- mm * pp + s * phi
  e2p <- (mm * mm + vv) * pp + mm * s * phi
  en <- exp(mm + vv / 2) * stats::pnorm((-mm - vv) / s)
  e2n <- exp(2 * mm + 2 * vv) * stats::pnorm((-mm - 2 * vv) / s)
  avg <- 21 * (en + ep) + 20 * pp - pn
  second <- 441 * e2n - 42 * en + pn + 441 * e2p + 840 * ep + 400 * pp
  out[ii] <- avg
  ov[ii] <- pmax(0, second - avg * avg)
  if (transform == "anti_trafo_divide_12") {
    out <- out / 12
    ov <- ov / 144
  }
  list(mean = out, variance = ov)
}
