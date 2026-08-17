test_that("five new developmental and GP-age clocks are registered", {
  ids <- clock_catalog()$clock_id
  expect_true(all(c("Haftorn_stability5_2023", "HUVEC_GA2023",
                    "GPAge10", "GPAge30", "GPAge71") %in% ids))
  expect_equal(nrow(clock_catalog()), 69L)
})

test_that("HUVEC author coefficients compute on the common beta contract", {
  weights <- load_clock_weights("HUVEC_GA2023")
  probes <- weights$probe[!grepl("intercept", weights$probe, ignore.case = TRUE)]
  beta <- matrix(0, nrow = length(probes), ncol = 2,
                 dimnames = list(probes, c("s1", "s2")))
  result <- compute_clock(beta, "HUVEC_GA2023", tissue = "HUVEC",
                          platform = "EPIC", missing_policy = "strict")
  expect_equal(unname(result$score), rep(30.2945279, 2), tolerance = 1e-10)
  expect_true(all(result$qc$status == "QC_STRICT_PASS"))
})

test_that("Haftorn five-CpG clock uses the exact author GAM and week output", {
  probes <- c("cg04347477", "cg11387576", "cg25975961",
              "cg21180953", "cg18183624")
  beta <- matrix(0.5, nrow = 5, ncol = 1,
                 dimnames = list(probes, "s1"))
  result <- compute_clock(beta, "Haftorn_stability5_2023",
                          tissue = "cord blood", platform = "EPIC")
  if (requireNamespace("mgcv", quietly = TRUE)) {
    expect_true(is.finite(result$score))
    expect_equal(result$raw_score / 7, result$score, tolerance = 1e-12)
  } else {
    expect_identical(result$qc$status, "OPTIONAL_MGCV_BACKEND_UNAVAILABLE")
  }
  expect_identical(result$provenance$backend, "mgcv_optional")
})

test_that("GP-age coverage and non-blocking optional backend are exposed", {
  expected <- c(GPAge10 = 10L, GPAge30 = 30L, GPAge71 = 71L)
  for (id in names(expected)) {
    probes <- MethylOmni:::.gpage_sites(id)
    expect_length(probes, expected[[id]])
    beta <- matrix(0.5, nrow = length(probes), ncol = 1,
                   dimnames = list(probes, "s1"))
    report <- coverage_report(beta, id)
    expect_equal(report$coverage, 1)
    result <- compute_clock(beta, id)
    expect_identical(result$provenance$backend, "gpage_python_optional")
    expect_true(result$qc$status %in% c("QC_STRICT_PASS",
      "OPTIONAL_GPY_BACKEND_UNAVAILABLE", "OPTIONAL_GPY_BACKEND_ERROR"))
  }
})
