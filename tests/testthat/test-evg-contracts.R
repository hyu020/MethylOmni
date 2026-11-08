.evg_contract_fixture <- function() {
  path <- tempfile("evg_resource_")
  dir.create(path)
  probes <- sprintf("cg%08d", 1:8)
  utils::write.csv(data.frame(probe = c("(Intercept)", probes), coefficient = c(5, seq_len(8) / 10)),
                   file.path(path, "Hannum2013.csv"), row.names = FALSE)
  set.seed(123)
  beta <- matrix(runif(80, .2, .8), 8, dimnames = list(probes, paste0("S", 1:10)))
  reference <- matrix(runif(240, .2, .8), 8, dimnames = list(probes, paste0("R", 1:30)))
  list(path = path, beta = beta, reference = reference)
}

test_that("EVG export aligns every named sample input", {
  f <- .evg_contract_fixture()
  on.exit(unlink(f$path, recursive = TRUE), add = TRUE)
  ids <- colnames(f$beta)
  exposure <- setNames(seq_len(10), ids)
  families <- setNames(rep(1:5, each = 2), ids)
  cov <- matrix(seq_len(10), ncol = 1, dimnames = list(ids, "age"))
  b <- export_evg_inputs(f$beta, "Hannum2013", exposure = rev(exposure),
    covariates = cov[10:1, , drop = FALSE], clusters = rev(families), resource_dir = f$path)
  expect_equal(unname(b$exposure), seq_len(10))
  expect_equal(b$clusters, as.character(families))
  expect_equal(unname(b$covariates[, 1]), seq_len(10))
  expect_equal(drop(b$B %*% b$W) + unname(b$intercepts), drop(b$scores), ignore_attr = TRUE)
  bad <- exposure; names(bad)[1] <- "unknown"
  expect_error(export_evg_inputs(f$beta, "Hannum2013", exposure = bad), "sample IDs")
  names(bad) <- rep("S1", 10)
  expect_error(export_evg_inputs(f$beta, "Hannum2013", exposure = bad), "sample IDs")
})

test_that("missing required probes and original weights survive CSV export", {
  f <- .evg_contract_fixture()
  on.exit(unlink(f$path, recursive = TRUE), add = TRUE)
  target <- f$beta[-8, , drop = FALSE]
  destination <- file.path(f$path, "export")
  b <- export_evg_inputs(target, "Hannum2013", reference_beta = f$reference,
                         resource_dir = f$path, out_dir = destination)
  expect_equal(dim(b$B), c(10L, 8L))
  expect_true(all(is.na(b$B[, 8])))
  expect_true(all(b$missing_mask[, 8]))
  expect_true(b$platform_missing[[8]])
  expect_equal(unname(b$W[8, 1]), .8)
  expect_true(all(is.finite(b$scores)))
  expect_equal(b$clock_metadata$score_space, "native_output")
  expect_true(all(file.exists(file.path(destination,
    c("missing_mask.csv", "probe_metadata.csv", "intercepts.csv", "clock_metadata.csv", "bundle_metadata.csv")))))
  expect_error(export_evg_inputs(target, "Hannum2013", resource_dir = f$path,
                                 out_dir = destination), "already contains")
})

test_that("automatic data-frame row numbers remain positional for numeric sample IDs", {
  f <- .evg_contract_fixture()
  on.exit(unlink(f$path, recursive = TRUE), add = TRUE)
  colnames(f$beta) <- as.character(c(2, 1, 3:10))
  cov <- data.frame(age = seq_len(10))
  positional <- export_evg_inputs(f$beta, "Hannum2013", covariates = cov, resource_dir = f$path)
  expect_equal(unname(positional$covariates[, 1]), seq_len(10))
  rownames(cov) <- as.character(seq_len(10))
  named <- export_evg_inputs(f$beta, "Hannum2013", covariates = cov, resource_dir = f$path)
  expect_equal(unname(named$covariates[, 1]), c(2L, 1L, 3:10))
})

test_that("scores-only export supports nonlinear clocks without weight substitution", {
  f <- .evg_contract_fixture()
  on.exit(unlink(f$path, recursive = TRUE), add = TRUE)
  id <- clock_catalog()$clock_id[clock_catalog()$engine != "linear"][1]
  b <- export_evg_inputs(f$beta, id, mode = "scores", resource_dir = f$path)
  expect_null(b$B)
  expect_null(b$W)
  expect_equal(b$clock_ids, id)
  expect_equal(dim(b$scores), c(10L, 1L))
  expect_error(export_evg_inputs(f$beta, id, mode = "linear"), "nonlinear")
})

test_that("GlobalClock exports its linear weights with native scores", {
  skip_if_not_installed("MethylOmniData")
  w <- load_clock_weights("GlobalClock12")
  probes <- w$probe[w$probe != "(Intercept)"]
  beta <- matrix(.5, length(probes), 3, dimnames = list(probes, c("S1", "S2", "S3")))
  b <- export_evg_inputs(beta, "GlobalClock12", mode = "linear", missing_policy = "strict")
  expect_equal(b$weight_clock_ids, "GlobalClock12")
  expect_equal(drop(b$B %*% b$W) + unname(b$intercepts), drop(b$scores), ignore_attr = TRUE)
  expect_equal(b$clock_metadata$weight_space, "beta_linear_predictor")
})
