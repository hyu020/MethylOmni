test_that("reference imputation is gated and audited", {
  resource_dir <- tempfile("methylomni-test-weights-")
  dir.create(resource_dir)
  write.csv(
    data.frame(
      probe = c("intercept", "cg09809672", "cg02228185", "cg19761273"),
      coefficient = c(0, 1, 1, 1)
    ),
    file.path(resource_dir, "Weidner2014.csv"), row.names = FALSE
  )
  old <- options(MethylOmni.resource_dir = resource_dir)
  on.exit(options(old), add = TRUE)
  w <- MethylOmni::load_clock_weights("Weidner2014")
  req <- w$probe[!grepl("intercept", w$probe, ignore.case = TRUE)]
  beta <- matrix(0.5, nrow = length(req) - 1L, ncol = 2,
                 dimnames = list(req[-1L], c("s1", "s2")))
  ref <- setNames(rep(0.5, length(req)), req)
  z <- reference_impute_beta(beta, ref, "Weidner2014", max_impute_fraction = 0.5)
  expect_true(req[[1L]] %in% rownames(z$betaM))
  expect_equal(z$audit$decision, "PASS_REFERENCE_IMPUTATION")
  expect_equal(z$audit$structurally_missing_count, 1)
})
