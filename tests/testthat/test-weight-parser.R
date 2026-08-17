test_that("weight tables do not require an optional role column", {
  z <- data.frame(
    probe = c("(Intercept)", "cg00000001", "cg00000002"),
    coefficient = c(2, 3, -4), stringsAsFactors = FALSE
  )
  sw <- MethylOmni:::.split_weights(z)
  expect_equal(sw$intercept, 2)
  expect_equal(sw$weights, c(cg00000001 = 3, cg00000002 = -4))
})

test_that("explicit role labels remain supported", {
  z <- data.frame(
    probe = c("constant", "cg00000001"), coefficient = c(5, 2),
    role = c("intercept", "probe"), stringsAsFactors = FALSE
  )
  sw <- MethylOmni:::.split_weights(z)
  expect_equal(sw$intercept, 5)
  expect_equal(sw$weights, c(cg00000001 = 2))
})
