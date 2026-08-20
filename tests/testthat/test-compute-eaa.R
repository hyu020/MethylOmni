test_that("core score and EAA preserve sample order", {
  td <- tempfile(); dir.create(td)
  w <- data.frame(probe = c("(Intercept)", "cg1", "cg2"),
                  coefficient = c(0.1, 1, 2), role = c("intercept", "probe", "probe"))
  write.csv(w, file.path(td, "Hannum2013.csv"), row.names = FALSE)
  x <- matrix(c(.1, .2, .3, .4, .5, .6), nrow = 2,
              dimnames = list(c("cg1", "cg2"), c("s1", "s2", "s3")))
  age <- setNames(c(10, 20, 30), colnames(x))
  ans <- compute_clock(x, "Hannum2013", chronAge = age, resource_dir = td)
  expect_identical(names(ans$score), colnames(x))
  expect_equal(unname(ans$score), c(0.6, 1.2, 1.8))
  expect_identical(ans$eaa$sample_id, colnames(x))
  expect_true("Compatibility_Index" %in% names(ans$compatibility))
  expect_equal(nrow(ans$compatibility), ncol(x))
  expect_true(all(ans$eaa$DeltaAge_status == "COMPUTED_DIFFERENCE"))
})

test_that("Zhang BLUP has a 70 percent hard gate", {
  info <- clock_info("Zhang_BLUP2019")
  expect_true(info$hard_coverage_gate)
  expect_equal(info$min_coverage, 0.70)
})

test_that("EAA methods report explicit sample-level computability", {
  clock <- c(S1 = 41, S2 = NA, S3 = 65, S4 = 72)
  age <- c(S1 = 40, S2 = 50, S3 = 60, S4 = 70)
  out <- compute_eaa(clock, age)
  expect_equal(out$DeltaAge[[1L]], 1)
  expect_equal(out$DeltaAge_status[[2L]], "NOT_COMPUTABLE_MISSING_CLOCK_OR_AGE")
  expect_true(all(out$IEAA_status == "NOT_COMPUTABLE_CELL_COUNTS_REQUIRED"))
  expect_true(all(out$EEAA_status == "NOT_COMPUTABLE_EXTRINSIC_AGE_REQUIRED"))
  expect_equal(out$ResidualEAA_status[[2L]], "NOT_COMPUTABLE_MISSING_CLOCK_OR_AGE")
})

test_that("GAA preserves missing gestational-age states", {
  clock <- c(S1 = 39, S2 = 40, S3 = NA)
  ga <- c(S1 = 38, S2 = NA, S3 = 39)
  out <- compute_gaa(clock, ga)
  expect_equal(out$GAA[[1L]], 1)
  expect_true(all(grepl("NOT_COMPUTABLE", out$GAA_status[-1L])))
})
