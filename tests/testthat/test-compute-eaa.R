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
})

test_that("Zhang BLUP has a 70 percent hard gate", {
  info <- clock_info("Zhang_BLUP2019")
  expect_true(info$hard_coverage_gate)
  expect_equal(info$min_coverage, 0.70)
})
