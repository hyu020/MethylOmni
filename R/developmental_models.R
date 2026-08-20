.gpage_sites <- function(clock) {
  path <- .complex_resource_path("GPAge_sites.csv")
  sites <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  sites <- sites[sites$clock_id == clock, , drop = FALSE]
  sites <- sites[order(sites$position), , drop = FALSE]
  as.character(sites$probe)
}

.score_haftorn_stability5 <- function(betaM, clock, missing_policy) {
  required <- c("cg04347477", "cg11387576", "cg25975961",
                "cg21180953", "cg18183624")
  qc <- .complex_qc(betaM, clock, required, 1, TRUE, missing_policy)
  value <- raw <- setNames(rep(NA_real_, ncol(betaM)), colnames(betaM))
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    eligible <- qc$status == "QC_STRICT_PASS"
    qc$status[eligible] <- "OPTIONAL_MGCV_BACKEND_UNAVAILABLE"
    return(list(value = value, raw = raw, qc = qc, auxiliary = data.frame()))
  }
  allowed <- qc$status == "QC_STRICT_PASS"
  if (!any(allowed)) {
    return(list(value = value, raw = raw, qc = qc, auxiliary = data.frame()))
  }
  model_env <- new.env(parent = baseenv())
  load(.complex_resource_path("Haftorn_stable_clock_5_cpg.RData"), envir = model_env)
  model <- model_env$mod.gam
  if (is.null(model)) stop("Haftorn stability model does not contain mod.gam.", call. = FALSE)
  newdata <- as.data.frame(t(betaM[required, allowed, drop = FALSE]),
                           check.names = FALSE)
  pred_days <- as.numeric(stats::predict(model, newdata = newdata))
  raw[allowed] <- pred_days
  value[allowed] <- pred_days / 7
  list(value = value, raw = raw, qc = qc, auxiliary = data.frame())
}

.score_gpage <- function(betaM, info, missing_policy) {
  clock <- info$clock_id[[1L]]
  required <- .gpage_sites(clock)
  qc <- .complex_qc(betaM, clock, required, info$min_coverage[[1L]],
                    isTRUE(info$hard_coverage_gate[[1L]]), missing_policy,
                    rescue_status = "QC_DROPOUT_FAIL", max_missing = 0)
  value <- raw <- setNames(rep(NA_real_, ncol(betaM)), colnames(betaM))
  has_backend <- requireNamespace("reticulate", quietly = TRUE) &&
    isTRUE(tryCatch(reticulate::py_module_available("GPy"), error = function(e) FALSE))
  if (!has_backend) {
    eligible <- qc$status == "QC_STRICT_PASS"
    qc$status[eligible] <- "OPTIONAL_GPY_BACKEND_UNAVAILABLE"
    return(list(value = value, raw = raw, qc = qc, auxiliary = data.frame()))
  }
  allowed <- qc$status == "QC_STRICT_PASS"
  if (!any(allowed)) {
    return(list(value = value, raw = raw, qc = qc, auxiliary = data.frame()))
  }
  x <- matrix(NA_real_, nrow = length(required), ncol = ncol(betaM),
              dimnames = list(required, colnames(betaM)))
  present <- intersect(required, rownames(betaM))
  x[present, ] <- betaM[present, , drop = FALSE]
  helper <- system.file("python", "gpage_backend.py", package = "MethylOmni")
  backend <- new.env(parent = baseenv())
  error_message <- NULL
  predictions <- tryCatch({
    reticulate::source_python(helper, envir = backend)
    backend$predict_gpage(.complex_resource_path(info$resource_file[[1L]]),
                         t(x[, allowed, drop = FALSE]))
  }, error = function(e) {
    error_message <<- conditionMessage(e)
    NULL
  })
  if (is.null(predictions)) {
    qc$status[allowed] <- "OPTIONAL_GPY_BACKEND_ERROR"
    return(list(value = value, raw = raw, qc = qc,
                auxiliary = data.frame(error = error_message, stringsAsFactors = FALSE)))
  }
  predictions <- as.numeric(predictions)
  raw[allowed] <- predictions
  value[allowed] <- predictions
  list(value = value, raw = raw, qc = qc, auxiliary = data.frame())
}
