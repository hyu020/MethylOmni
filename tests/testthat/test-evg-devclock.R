test_that("cabrp_clock_score and export_evg_inputs work with synthetic resource weights", {
  tmp_res <- tempfile("methylomni_res_")
  dir.create(tmp_res, recursive = TRUE)
  on.exit(unlink(tmp_res, recursive = TRUE), add = TRUE)

  probes <- sprintf("cg%08d", 1:12)
  w_df <- data.frame(
    probe = c("(Intercept)", probes[1:8]),
    coefficient = c(5.0, seq(0.1, 0.8, length.out = 8)),
    stringsAsFactors = FALSE
  )
  utils::write.csv(w_df, file.path(tmp_res, "Hannum2013.csv"), row.names = FALSE)

  set.seed(123)
  ref_beta <- matrix(runif(12 * 30, 0.2, 0.8), nrow = 12, ncol = 30,
                     dimnames = list(probes, sprintf("REF_%02d", 1:30)))
  test_beta <- matrix(runif(12 * 10, 0.2, 0.8), nrow = 12, ncol = 10,
                      dimnames = list(probes, sprintf("SMP_%02d", 1:10)))
  test_beta[1, 1:3] <- NA_real_

  fit_v2 <- compute_clock_v2(
    test_beta,
    clock = "Hannum2013",
    reference_beta = ref_beta,
    resource_dir = tmp_res
  )
  expect_equal(length(fit_v2$score), 10L)
  expect_true(all(is.finite(fit_v2$score)))
  expect_true(all(fit_v2$score_variance[1:3] > 0))
  expect_equal(unname(fit_v2$score_variance[4:10]), rep(0, 7))

  out_dir <- file.path(tmp_res, "evg_out")
  bundle <- export_evg_inputs(
    test_beta,
    clockNames = "Hannum2013",
    exposure = rnorm(10),
    clusters = rep(1:5, each = 2),
    reference_beta = ref_beta,
    out_dir = out_dir,
    resource_dir = tmp_res
  )
  expect_equal(dim(bundle$B), c(10L, 8L))
  expect_equal(dim(bundle$W), c(8L, 1L))
  expect_equal(dim(bundle$scores), c(10L, 1L))
  expect_true(file.exists(file.path(out_dir, "B.csv")))
  expect_true(file.exists(file.path(out_dir, "W.csv")))
  expect_true(file.exists(file.path(out_dir, "scores.csv")))
})
