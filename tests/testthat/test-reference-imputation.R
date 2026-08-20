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
  expect_equal(z$audit$reference_independence,
               "UNVERIFIED_REFERENCE_SAMPLE_IDS_NOT_PROVIDED")
})

test_that("reference-target overlap is blocked and independence is auditable", {
  resource_dir <- tempfile("methylomni-test-weights-")
  dir.create(resource_dir)
  write.csv(data.frame(probe = c("intercept", "cg1"), coefficient = c(0, 1)),
            file.path(resource_dir, "Weidner2014.csv"), row.names = FALSE)
  old <- options(MethylOmni.resource_dir = resource_dir)
  on.exit(options(old), add = TRUE)
  beta <- matrix(0.5, nrow = 1, ncol = 2,
                 dimnames = list("cg1", c("target1", "target2")))
  ref <- c(cg1 = 0.4)
  expect_error(
    reference_impute_beta(beta, ref, "Weidner2014",
                          reference_id = "leaky", reference_sample_ids = c("target1", "ref2")),
    "overlap"
  )
  safe <- reference_impute_beta(
    beta, ref, "Weidner2014", reference_id = "external_v1",
    reference_sample_ids = c("ref1", "ref2"), reference_frozen_at = "2026-08-21"
  )
  expect_equal(safe$reference_provenance$overlap_count, 0L)
  expect_equal(safe$reference_provenance$reference_independence,
               "VERIFIED_NO_SAMPLE_ID_OVERLAP")
})
