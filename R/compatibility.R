.normalise_text <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[_-]+", " ", x)
  x <- gsub("\\s+", " ", x)
  x
}

.tissue_aliases <- c(
  "blood" = "blood", "whole blood" = "blood", "adult blood" = "blood",
  "adult whole blood" = "blood", "peripheral blood" = "blood", "venous blood" = "blood",
  "cord blood" = "cord_blood", "umbilical cord blood" = "cord_blood", "ucb" = "cord_blood",
  "placenta" = "placenta", "placental tissue" = "placenta", "human placenta" = "placenta",
  "buccal" = "buccal", "buccal cells" = "buccal", "saliva" = "saliva", "skin" = "skin",
  "brain" = "brain", "brain cortex" = "brain_cortex", "cortex" = "brain_cortex",
  "huvec" = "huvec", "human umbilical vein endothelial cells" = "huvec",
  "pediatric multi tissue" = "pediatric_multi_tissue",
  "multi tissue" = "multi_tissue", "pan tissue" = "multi_tissue"
)

.platform_aliases <- c(
  "27k" = "27K", "humanmethylation27" = "27K", "gpl8490" = "27K",
  "450k" = "450K", "humanmethylation450" = "450K", "gpl13534" = "450K",
  "epic" = "EPICv1", "epic v1" = "EPICv1", "epicv1" = "EPICv1",
  "methylationepic" = "EPICv1", "gpl21145" = "EPICv1",
  "epic v2" = "EPICv2", "epicv2" = "EPICv2",
  "methylationepic v2" = "EPICv2", "gpl33022" = "EPICv2"
)

.canonical_tissue <- function(x) {
  z <- .normalise_text(x)
  out <- unname(.tissue_aliases[z])
  out[is.na(x) | !nzchar(z)] <- NA_character_
  unknown <- is.na(out) & !is.na(x) & nzchar(z)
  out[unknown] <- paste0("unmapped:", z[unknown])
  out
}

.canonical_platform <- function(x) {
  z <- .normalise_text(x)
  out <- unname(.platform_aliases[z])
  out[is.na(x) | !nzchar(z)] <- NA_character_
  unknown <- is.na(out) & !is.na(x) & nzchar(z)
  out[unknown] <- paste0("unmapped:", z[unknown])
  out
}

.expected_tissues <- function(expected) {
  raw <- unlist(strsplit(as.character(expected)[1L], "\\|"), use.names = FALSE)
  unique(.canonical_tissue(raw))
}

.expected_platforms <- function(expected) {
  raw <- unlist(strsplit(as.character(expected)[1L], "\\|"), use.names = FALSE)
  unique(.canonical_platform(raw))
}

.tissue_match <- function(expected, observed) {
  expected <- .expected_tissues(expected)
  observed <- .canonical_tissue(observed)
  score <- rep(NA_real_, length(observed))
  status <- rep("TISSUE_UNKNOWN", length(observed))
  known <- !is.na(observed) & !startsWith(observed, "unmapped:")
  universal <- "multi_tissue" %in% expected
  score[known] <- if (universal) 1 else as.numeric(observed[known] %in% expected)
  status[known & score == 1] <- "TISSUE_MATCH"
  status[known & score == 0] <- "TISSUE_MISMATCH"
  status[!is.na(observed) & startsWith(observed, "unmapped:")] <- "TISSUE_UNMAPPED"
  list(score = score, status = status, canonical = observed,
       expected = paste(expected, collapse = "|"))
}

.platform_match <- function(expected, observed) {
  expected <- .expected_platforms(expected)
  observed <- .canonical_platform(observed)
  score <- rep(NA_real_, length(observed))
  status <- rep("PLATFORM_UNKNOWN", length(observed))
  known <- !is.na(observed) & !startsWith(observed, "unmapped:")
  score[known] <- as.numeric(observed[known] %in% expected)
  status[known & score == 1] <- "PLATFORM_MATCH"
  status[known & score == 0] <- "PLATFORM_NOT_IN_TRAINING_SET"
  status[!is.na(observed) & startsWith(observed, "unmapped:")] <- "PLATFORM_UNMAPPED"
  list(score = score, status = status, canonical = observed,
       expected = paste(expected, collapse = "|"))
}

.context_length <- function(...) {
  lengths <- vapply(list(...), function(x) if (is.null(x)) 0L else length(x), integer(1))
  max(c(1L, lengths))
}

.infer_sample_ids <- function(sample_ids = NULL, ..., n) {
  if (!is.null(sample_ids)) {
    sample_ids <- as.character(sample_ids)
    if (length(sample_ids) != n || anyNA(sample_ids) || any(!nzchar(sample_ids)) || anyDuplicated(sample_ids)) {
      stop("`sample_ids` must be unique, non-missing, and match the context length.", call. = FALSE)
    }
    return(sample_ids)
  }
  for (x in list(...)) {
    nm <- names(x)
    if (!is.null(x) && length(x) == n && !is.null(nm) &&
        !anyNA(nm) && all(nzchar(nm)) && !anyDuplicated(nm)) return(nm)
  }
  paste0("sample_", seq_len(n))
}

.align_context <- function(x, sample_ids, argument, reorder = FALSE,
                           numeric = FALSE, default = NA) {
  n <- length(sample_ids)
  if (is.null(x)) {
    if (isTRUE(numeric)) return(rep(NA_real_, n))
    return(rep(as.character(default), n))
  }
  old_names <- names(x)
  if (length(x) == 1L) {
    x <- rep(x, n)
    names(x) <- sample_ids
  } else {
    if (length(x) != n) stop("`", argument, "` must have length 1 or one value per sample.", call. = FALSE)
    if (!is.null(old_names)) {
      if (anyNA(old_names) || any(!nzchar(old_names)) || anyDuplicated(old_names)) {
        stop("names(", argument, ") must be unique and non-missing.", call. = FALSE)
      }
      if (isTRUE(reorder)) {
        if (!setequal(old_names, sample_ids)) stop("names(", argument, ") must match sample_ids.", call. = FALSE)
        x <- x[sample_ids]
      } else if (!identical(old_names, sample_ids)) {
        stop("names(", argument, ") must be identical to sample_ids, including order.", call. = FALSE)
      }
    }
  }
  if (isTRUE(numeric)) suppressWarnings(x <- as.numeric(x)) else x <- as.character(x)
  unname(x)
}

.score_unit <- function(target) {
  switch(as.character(target)[1L],
    chronological_age = "years", biological_age = "years",
    mortality_risk_age = "years", gestational_age = "weeks",
    telomere_length = "model_telomere_units", pace_of_aging = "rate",
    mitotic_age = "model_mitotic_units", mortality_risk = "risk_score",
    intrinsic_capacity = "score", "model_units")
}

.rescue_from_qc <- function(qc_status, missing_policy = NULL) {
  qc_status <- as.character(qc_status)
  out <- rep("none", length(qc_status))
  out[grepl("DWR", qc_status, fixed = TRUE)] <- "dwr"
  out[grepl("REFERENCE_IMPUTED", qc_status, fixed = TRUE)] <- "reference_imputation"
  out[grepl("ZERO_FILLED", qc_status, fixed = TRUE)] <- "published_zero_fill"
  out[grepl("PRESENT_ONLY", qc_status, fixed = TRUE)] <- "present_probe_only"
  out[grepl("IMPUTED_PASS", qc_status, fixed = TRUE)] <-
    if (identical(missing_policy, "row_mean")) "row_mean" else "imputation_unspecified"
  out[grepl("TRAINING_MEDIAN", qc_status, fixed = TRUE)] <- "training_median"
  out
}

#' Return accepted context vocabularies
#' @return A list containing tissue and platform alias tables. Canonical
#' platform `EPICv1` is intentionally distinct from `EPICv2`.
#' @export
compatibility_vocabularies <- function() {
  list(
    tissue = data.frame(alias = names(.tissue_aliases), canonical = unname(.tissue_aliases),
                        stringsAsFactors = FALSE),
    platform = data.frame(alias = names(.platform_aliases), canonical = unname(.platform_aliases),
                          stringsAsFactors = FALSE)
  )
}

#' Calculate a transparent sample-level Compatibility Index
#'
#' The index summarises probe coverage and model context. External
#' validation did not outperform probe coverage alone, so it must not be
#' interpreted as a calibrated probability of biological validity.
#'
#' @param clock Clock identifier.
#' @param tissue Observed tissue; length 1 or one value per sample.
#' @param platform Observed array platform; length 1 or one value per sample.
#' @param chronAge Chronological age in years.
#' @param coverage Backward-compatible alias for structural probe coverage.
#' @param sample_ids Explicit sample identifiers.
#' @param gestAge Gestational age in weeks for gestational-age clocks.
#' @param sample_coverage Per-sample finite required-probe coverage.
#' @param effective_weight_coverage Per-sample effective-weight coverage.
#' @param qc_status Per-sample clock QC status.
#' @param rescue_method Per-sample rescue method.
#' @param n_imputed Per-sample number of imputed or rescued probes.
#' @param score Optional per-sample clock score.
#' @param validation_tier Scientific validation tier.
#' @param model_version Model/package version.
#' @param resource_hash Model-resource checksum.
#' @param reorder_context Reorder named context vectors to `sample_ids`.
#' @export
compatibility_index <- function(clock, tissue = NULL, platform = NULL,
                                chronAge = NULL, coverage = NA_real_,
                                sample_ids = NULL, gestAge = NULL,
                                sample_coverage = NA_real_,
                                effective_weight_coverage = NA_real_,
                                qc_status = NA_character_, rescue_method = NA_character_,
                                n_imputed = NA_integer_, score = NA_real_,
                                validation_tier = "UNASSIGNED",
                                model_version = NA_character_,
                                resource_hash = NA_character_,
                                reorder_context = FALSE) {
  info <- clock_info(clock)
  n <- .context_length(sample_ids, tissue, platform, chronAge, gestAge, coverage,
                       sample_coverage, effective_weight_coverage, qc_status,
                       rescue_method, n_imputed, score)
  sample_ids <- .infer_sample_ids(sample_ids, tissue, platform, chronAge, gestAge, n = n)
  tissue <- .align_context(tissue, sample_ids, "tissue", reorder_context)
  platform <- .align_context(platform, sample_ids, "platform", reorder_context)
  chronAge <- .align_context(chronAge, sample_ids, "chronAge", reorder_context, numeric = TRUE)
  gestAge <- .align_context(gestAge, sample_ids, "gestAge", reorder_context, numeric = TRUE)
  structural <- .align_context(coverage, sample_ids, "coverage", reorder_context, numeric = TRUE)
  sample_cov <- .align_context(sample_coverage, sample_ids, "sample_coverage",
                               reorder_context, numeric = TRUE)
  ewc <- .align_context(effective_weight_coverage, sample_ids,
                        "effective_weight_coverage", reorder_context, numeric = TRUE)
  qc_status <- .align_context(qc_status, sample_ids, "qc_status", reorder_context)
  rescue_method <- .align_context(rescue_method, sample_ids, "rescue_method", reorder_context)
  n_imputed <- .align_context(n_imputed, sample_ids, "n_imputed", reorder_context, numeric = TRUE)
  score <- .align_context(score, sample_ids, "score", reorder_context, numeric = TRUE)

  if (all(!is.finite(sample_cov))) sample_cov <- structural
  if (all(!is.finite(ewc))) ewc <- sample_cov

  tm <- .tissue_match(info$tissue, tissue)
  pm <- .platform_match(info$platform, platform)
  context_age <- if (info$target[[1L]] == "gestational_age") gestAge else chronAge
  has_age_range <- is.finite(info$age_min[[1L]]) || is.finite(info$age_max[[1L]])
  age_score <- rep(NA_real_, n)
  age_status <- rep(if (has_age_range) "AGE_UNKNOWN" else "AGE_RANGE_NOT_DEFINED", n)
  age_distance <- rep(NA_real_, n)
  if (has_age_range) {
    known_age <- is.finite(context_age)
    inside <- known_age & (!is.finite(info$age_min[[1L]]) | context_age >= info$age_min[[1L]]) &
      (!is.finite(info$age_max[[1L]]) | context_age <= info$age_max[[1L]])
    outside <- known_age & !inside
    age_score[inside] <- 1
    age_score[outside] <- 0
    age_status[inside] <- "AGE_IN_TRAINING_RANGE"
    age_status[outside] <- "AGE_OUTSIDE_TRAINING_RANGE"
    lower_distance <- if (is.finite(info$age_min[[1L]])) pmax(info$age_min[[1L]] - context_age, 0) else 0
    upper_distance <- if (is.finite(info$age_max[[1L]])) pmax(context_age - info$age_max[[1L]], 0) else 0
    age_distance[known_age] <- lower_distance[known_age] + upper_distance[known_age]
  }

  pieces <- cbind(tissue = tm$score, platform = pm$score, age = age_score,
                  structural_coverage = structural, sample_coverage = sample_cov,
                  effective_weight_coverage = ewc)
  weights <- c(tissue = 0.25, platform = 0.15, age = 0.20,
               structural_coverage = 0.15, sample_coverage = 0.10,
               effective_weight_coverage = 0.15)
  index <- vapply(seq_len(n), function(i) {
    keep <- is.finite(pieces[i, ])
    if (!any(keep)) return(NA_real_)
    sum(pieces[i, keep] * weights[keep]) / sum(weights[keep])
  }, numeric(1))

  hard_coverage <- isTRUE(info$hard_coverage_gate[[1L]]) &
    ((is.finite(structural) & structural < info$min_coverage[[1L]]) |
       (is.finite(sample_cov) & sample_cov < info$min_coverage[[1L]]))
  qc_failure <- !is.na(qc_status) & grepl(
    "FAIL|UNAVAILABLE|ERROR|MISSING_AGE_OR_SEX|NOT_COMPUTABLE|NO_FINITE", qc_status)
  hard_fail <- hard_coverage | qc_failure

  reasons <- vector("list", n)
  for (i in seq_len(n)) {
    r <- character()
    if (tm$status[i] == "TISSUE_MISMATCH") r <- c(r, "TISSUE_MISMATCH")
    if (tm$status[i] %in% c("TISSUE_UNKNOWN", "TISSUE_UNMAPPED")) r <- c(r, tm$status[i])
    if (pm$status[i] == "PLATFORM_NOT_IN_TRAINING_SET") r <- c(r, "PLATFORM_NOT_IN_TRAINING_SET")
    if (pm$status[i] %in% c("PLATFORM_UNKNOWN", "PLATFORM_UNMAPPED")) r <- c(r, pm$status[i])
    if (age_status[i] == "AGE_OUTSIDE_TRAINING_RANGE") r <- c(r, "AGE_OUTSIDE_TRAINING_RANGE")
    if (age_status[i] == "AGE_UNKNOWN") r <- c(r, "AGE_UNKNOWN")
    if (is.finite(structural[i]) && structural[i] < info$min_coverage[[1L]]) r <- c(r, "LOW_STRUCTURAL_COVERAGE")
    if (is.finite(sample_cov[i]) && sample_cov[i] < info$min_coverage[[1L]]) r <- c(r, "LOW_SAMPLE_COVERAGE")
    if (is.finite(ewc[i]) && ewc[i] < info$min_coverage[[1L]]) r <- c(r, "LOW_EFFECTIVE_WEIGHT_COVERAGE")
    if (!is.na(rescue_method[i]) && nzchar(rescue_method[i]) && rescue_method[i] != "none") r <- c(r, "RESCUED_INPUT")
    if (hard_coverage[i]) r <- c(r, "HARD_COVERAGE_GATE")
    if (qc_failure[i]) r <- c(r, paste0("QC_", qc_status[i]))
    reasons[[i]] <- unique(r)
  }
  explicit_caution <- tm$status == "TISSUE_MISMATCH" |
    pm$status == "PLATFORM_NOT_IN_TRAINING_SET" |
    age_status == "AGE_OUTSIDE_TRAINING_RANGE" |
    (!is.na(rescue_method) & nzchar(rescue_method) & rescue_method != "none") |
    (is.finite(index) & index < 0.75)
  context_unknown <- tm$status %in% c("TISSUE_UNKNOWN", "TISSUE_UNMAPPED") |
    pm$status %in% c("PLATFORM_UNKNOWN", "PLATFORM_UNMAPPED") |
    age_status == "AGE_UNKNOWN"
  tier_verified <- as.character(validation_tier)[1L] %in% c("A", "B")
  traffic <- ifelse(hard_fail, "RED",
                    ifelse(explicit_caution, "YELLOW",
                           ifelse(context_unknown | !tier_verified, "UNVERIFIED", "GREEN")))

  data.frame(
    sample_id = sample_ids, clock_id = rep(clock, n), score = score,
    score_unit = rep(.score_unit(info$target), n), Compatibility_Index = index,
    traffic_light = traffic, compatibility_model = "rule_v0.3.0_external_validation_downgrade",
    calibration_state = "RULE_BASED_NOT_CALIBRATED_PROBABILITY",
    tissue_observed = tissue, tissue_canonical = tm$canonical,
    tissue_expected = tm$expected, tissue_score = tm$score, tissue_status = tm$status,
    platform_observed = platform, platform_canonical = pm$canonical,
    platform_expected = pm$expected, platform_score = pm$score, platform_status = pm$status,
    age_observed = context_age,
    age_unit = if (info$target[[1L]] == "gestational_age") "weeks" else "years",
    age_min = info$age_min[[1L]], age_max = info$age_max[[1L]],
    age_score = age_score, age_status = age_status,
    age_extrapolation_distance = age_distance,
    structural_coverage = structural, sample_coverage = sample_cov,
    effective_weight_coverage = ewc, minimum_coverage = info$min_coverage[[1L]],
    hard_coverage_gate = info$hard_coverage_gate[[1L]], qc_status = qc_status,
    rescue_method = rescue_method, n_imputed = as.integer(n_imputed),
    hard_fail = hard_fail,
    warning_codes = vapply(reasons, paste, collapse = ";", character(1)),
    validation_tier = rep(as.character(validation_tier)[1L], n),
    model_version = rep(as.character(model_version)[1L], n),
    resource_hash = rep(as.character(resource_hash)[1L], n),
    stringsAsFactors = FALSE
  )
}
