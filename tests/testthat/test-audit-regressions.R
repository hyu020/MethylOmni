test_that("EpiTOC1 zero-fill rescue keeps the published fixed denominator", {
  skip_if_not_installed("MethylOmniData")
  required <- MethylOmni:::.complex_required_probes(clock_info("EpiTOC1"))
  beta <- matrix(0.5, nrow = length(required), ncol = 1L,
                 dimnames = list(required, "S1"))
  dropped <- beta[-1L, , drop = FALSE]
  fit <- compute_clock(dropped, "EpiTOC1", missing_policy = "dwr")

  expect_equal(unname(fit$score), 0.5 * (length(required) - 1) / length(required))
  expect_equal(fit$qc$status, "QC_ZERO_FILLED")
})

test_that("DNAmFitAge declares and satisfies its GrimAge dependency", {
  skip_if_not_installed("MethylOmniData")
  required <- MethylOmni:::.complex_required_probes(clock_info("DNAmFitAge2023"))
  grim_required <- MethylOmni:::.complex_required_probes(clock_info("GrimAgeV1"))
  expect_true(all(grim_required %in% required))

  beta <- matrix(0.5, nrow = length(required), ncol = 2L,
                 dimnames = list(required, c("F", "M")))
  fit <- compute_clock(
    beta, "DNAmFitAge2023",
    chronAge = c(F = 40, M = 45), sexVec = c(F = "Female", M = "Male"),
    missing_policy = "strict"
  )
  expect_true(all(is.finite(fit$score)))
  expect_equal(fit$qc$status, rep("QC_STRICT_PASS", 2L))
})

test_that("all-NA inputs trigger red safety states", {
  input <- matrix(NA_real_, nrow = 2L, ncol = 1L,
                  dimnames = list(c("cg1", "cg2"), "S1"))
  audit <- audit_input(input)
  expect_false(audit$pass)
  expect_equal(audit$status, "ALERT_NO_FINITE_BETA")

  skip_if_not_installed("MethylOmniData")
  ref <- readRDS(MethylOmniData::reference_resource_path("adult_blood_epidish"))
  beta <- matrix(NA_real_, nrow = nrow(ref), ncol = 1L,
                 dimnames = list(rownames(ref), "S1"))
  dec <- deconvolve_cells(beta, reference_id = "adult_blood_epidish")
  expect_equal(dec$qc$traffic_light, "ALERT")
  expect_equal(dec$qc$status, "ALERT_TOO_FEW_FINITE_PROBES")
  expect_true(all(is.na(dec$proportions)))
})

test_that("simplex deconvolution converges on identifiable reference mixtures", {
  set.seed(20260821)
  ref <- matrix(runif(1200), nrow = 200L, ncol = 6L,
                dimnames = list(paste0("cg", seq_len(200L)), paste0("C", 1:6)))
  truth <- c(0.08, 0.12, 0.20, 0.10, 0.30, 0.20)
  beta <- matrix(ref %*% truth, ncol = 1L,
                 dimnames = list(rownames(ref), "mix1"))
  fit <- deconvolve_cells(beta, reference_id = "fixture",
                          reference_matrix = ref, maxit = 1000L)
  expect_true(fit$qc$solver_converged)
  expect_equal(fit$qc$status, "PASS")
  expect_equal(as.numeric(fit$proportions[1L, ]), truth, tolerance = 5e-5)
})

test_that("epiMarker applies minCoverage", {
  skip_if_not_installed("MethylOmniData")
  required <- names(MethylOmni:::.split_weights(load_clock_weights("Horvath2013"))$weights)
  beta <- matrix(0.5, nrow = length(required) - 1L, ncol = 1L,
                 dimnames = list(required[-1L], "S1"))
  retained <- epiMarker(beta, "Horvath2013", minCoverage = 0.90,
                        missing_policy = "dwr", verbose = FALSE)
  removed <- epiMarker(beta, "Horvath2013", minCoverage = 1,
                       missing_policy = "dwr", verbose = FALSE)
  expect_true("Horvath2013" %in% names(retained@scores))
  expect_false("Horvath2013" %in% names(removed@scores))
})

test_that("reference imputation does not alter probes outside selected clocks", {
  skip_if_not_installed("MethylOmniData")
  required <- names(MethylOmni:::.split_weights(load_clock_weights("Horvath2013"))$weights)
  beta <- matrix(0.5, nrow = length(required), ncol = 1L,
                 dimnames = list(required, "S1"))
  beta <- rbind(beta, EXTRA_NOT_REQUIRED = NA_real_)
  reference <- setNames(rep(0.4, nrow(beta)), rownames(beta))
  reference[["EXTRA_NOT_REQUIRED"]] <- 0.7

  fit <- reference_impute_beta(beta, reference, "Horvath2013")
  expect_true(is.na(fit$betaM["EXTRA_NOT_REQUIRED", "S1"]))
  expect_equal(nrow(fit$filled_values), 0L)
})
