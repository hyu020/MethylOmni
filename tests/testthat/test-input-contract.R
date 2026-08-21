test_that("betaM follows CpG-by-sample contract", {
  x <- matrix(runif(12), 4, 3, dimnames = list(paste0("cg", 1:4), paste0("s", 1:3)))
  expect_equal(audit_input(x)$orientation, "CpG_by_sample")
  expect_error(audit_input(unname(x)), "rownames")
  y <- x; rownames(y)[2] <- rownames(y)[1]
  expect_error(audit_input(y), "unique")
  y <- x; y[1] <- 4
  expect_error(audit_input(y), "outside")
})

test_that("age and sex alignment matches OmniAge convention", {
  x <- matrix(runif(12), 4, 3, dimnames = list(paste0("cg", 1:4), paste0("s", 1:3)))
  expect_warning(MethylOmni:::.validate_age(c(1, 2, 3), colnames(x)), "position")
  age <- setNames(c(1, 2, 3), c("s2", "s1", "s3"))
  expect_error(MethylOmni:::.validate_age(age, colnames(x)), "including order")
  expect_identical(names(MethylOmni:::.validate_age(age, colnames(x), reorder = TRUE)), colnames(x))
  sex <- setNames(c("Male", "Female", "Female"), colnames(x))
  expect_identical(MethylOmni:::.validate_sex(sex, colnames(x)), sex)
})

test_that("chunked compute_clocks preserves scores, QC, and cohort residuals", {
  skip_if_not_installed("MethylOmniData")
  w <- load_clock_weights("Hannum2013")
  probes <- names(MethylOmni:::.split_weights(w)$weights)
  beta <- matrix(seq(.2, .8, length.out = length(probes) * 8L),
                 nrow = length(probes), ncol = 8L,
                 dimnames = list(probes, paste0("S", 1:8)))
  age <- setNames(seq(30, 65, length.out = 8L), colnames(beta))
  full <- compute_clocks(beta, "Hannum2013", chronAge = age,
                         tissue = "blood", platform = "450K")
  chunked <- compute_clocks(beta, "Hannum2013", chronAge = age,
                            tissue = "blood", platform = "450K", batch_size = 3L)
  expect_equal(chunked@scores, full@scores)
  expect_equal(chunked@qc, full@qc)
  expect_equal(chunked@compatibility, full@compatibility)
  expect_equal(chunked@eaa, full@eaa, tolerance = 1e-12)
  expect_match(chunked@status, "completed_in_3_chunks")
})

test_that("batch_size validates its contract", {
  beta <- matrix(.5, nrow = 2L, ncol = 2L,
                 dimnames = list(c("cg1", "cg2"), c("S1", "S2")))
  expect_error(compute_clocks(beta, "Hannum2013", batch_size = 0), "positive integer")
  expect_error(compute_clocks(beta, "Hannum2013", batch_size = 1.5), "positive integer")
})
