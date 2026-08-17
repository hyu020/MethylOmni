.normalise_text <- function(x) tolower(trimws(as.character(x)))

.tissue_match <- function(expected, observed) {
  if (is.null(observed) || is.na(observed) || !nzchar(observed)) return(NA_real_)
  e <- .normalise_text(unlist(strsplit(expected, "\\|")))
  o <- .normalise_text(observed)[1L]
  if ("multi-tissue" %in% e || any(e == o)) return(1)
  reverse_hit <- any(vapply(e, function(q) grepl(q, o, fixed = TRUE), logical(1)))
  if (any(grepl(o, e, fixed = TRUE)) || reverse_hit) return(0.7)
  0
}

.platform_match <- function(expected, observed) {
  if (is.null(observed) || is.na(observed) || !nzchar(observed)) return(NA_real_)
  e <- .normalise_text(unlist(strsplit(expected, "\\|")))
  o <- .normalise_text(observed)[1L]
  if (o %in% e) 1 else if (o == "epicv2" && "epic" %in% e) 0.75 else 0
}

#' Calculate a transparent Compatibility Index
#' @param clock Clock identifier.
#' @param tissue Observed tissue.
#' @param platform Observed array platform.
#' @param chronAge Chronological age vector in years.
#' @param coverage Required-probe coverage in [0,1].
#' @export
compatibility_index <- function(clock, tissue = NULL, platform = NULL,
                                chronAge = NULL, coverage = NA_real_) {
  info <- clock_info(clock)
  ts <- .tissue_match(info$tissue, tissue)
  ps <- .platform_match(info$platform, platform)
  if (is.null(chronAge) || all(is.na(info$age_min), is.na(info$age_max))) {
    age_score <- NA_real_
    age_out <- NA_real_
  } else {
    age <- as.numeric(chronAge)
    inside <- (is.na(info$age_min) | age >= info$age_min) & (is.na(info$age_max) | age <= info$age_max)
    age_score <- mean(inside)
    age_out <- mean(!inside)
  }
  pieces <- c(tissue = ts, platform = ps, age = age_score, coverage = coverage)
  weights <- c(tissue = 0.30, platform = 0.15, age = 0.20, coverage = 0.35)
  keep <- is.finite(pieces)
  index <- if (any(keep)) sum(pieces[keep] * weights[keep]) / sum(weights[keep]) else NA_real_
  hard_stop <- isTRUE(info$hard_coverage_gate) && is.finite(coverage) && coverage < info$min_coverage
  forced_alert <- is.finite(ts) && ts == 0
  forced_warning <- (is.finite(ps) && ps == 0) || (is.finite(age_out) && age_out > 0) ||
    (is.finite(coverage) && coverage < info$min_coverage)
  level <- if (hard_stop || forced_alert || (is.finite(index) && index < 0.50)) "ALERT" else
    if (forced_warning || (is.finite(index) && index < 0.75)) "WARNING" else "PASS"
  reasons <- character()
  if (is.finite(ts) && ts == 0) reasons <- c(reasons, "tissue_mismatch")
  if (is.finite(ps) && ps == 0) reasons <- c(reasons, "platform_mismatch")
  if (is.finite(age_out) && age_out > 0) reasons <- c(reasons, "age_outside_training_range")
  if (is.finite(coverage) && coverage < info$min_coverage) reasons <- c(reasons, "low_probe_coverage")
  data.frame(
    clock_id = clock, Compatibility_Index = index, traffic_light = level,
    tissue_score = ts, platform_score = ps, age_score = age_score,
    probe_coverage = coverage, hard_stop = hard_stop,
    alert_reasons = paste(reasons, collapse = ";"), stringsAsFactors = FALSE
  )
}
