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

