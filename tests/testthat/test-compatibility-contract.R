test_that("Compatibility is sample-by-clock and uses controlled vocabularies", {
  comp <- compatibility_index(
    "Hannum2013",
    sample_ids = c("S1", "S2", "S3"),
    tissue = c(S1 = "whole blood", S2 = "cord blood", S3 = NA_character_),
    platform = c(S1 = "450K", S2 = "EPICv2", S3 = "GPL13534"),
    chronAge = c(S1 = 50, S2 = 50, S3 = 150),
    coverage = c(S1 = 1, S2 = 1, S3 = 1),
    sample_coverage = c(S1 = 1, S2 = 1, S3 = 1),
    effective_weight_coverage = c(S1 = 1, S2 = 1, S3 = 1),
    qc_status = rep("QC_STRICT_PASS", 3), validation_tier = "A"
  )
  expect_equal(nrow(comp), 3L)
  expect_identical(comp$sample_id, c("S1", "S2", "S3"))
  expect_identical(comp$tissue_status,
                   c("TISSUE_MATCH", "TISSUE_MISMATCH", "TISSUE_UNKNOWN"))
  expect_identical(comp$platform_status,
                   c("PLATFORM_MATCH", "PLATFORM_NOT_IN_TRAINING_SET", "PLATFORM_MATCH"))
  expect_identical(comp$age_status,
                   c("AGE_IN_TRAINING_RANGE", "AGE_IN_TRAINING_RANGE", "AGE_OUTSIDE_TRAINING_RANGE"))
  expect_identical(comp$traffic_light, c("GREEN", "YELLOW", "YELLOW"))
  expect_true(all(comp$calibration_state == "RULE_BASED_NOT_CALIBRATED_PROBABILITY"))
})

test_that("EPICv1 and EPICv2 are not silently conflated", {
  comp <- compatibility_index(
    "Haftorn_EPIC_GA2021", sample_ids = c("v1", "v2"),
    tissue = "cord blood", platform = c("EPIC", "EPICv2"),
    gestAge = c(39, 39), coverage = 1, sample_coverage = 1,
    effective_weight_coverage = 1, qc_status = "QC_STRICT_PASS", validation_tier = "A"
  )
  expect_identical(comp$platform_canonical, c("EPICv1", "EPICv2"))
  expect_identical(comp$platform_status,
                   c("PLATFORM_MATCH", "PLATFORM_NOT_IN_TRAINING_SET"))
  expect_identical(comp$traffic_light, c("GREEN", "YELLOW"))
})

test_that("compute_clock returns sample-level compatibility and QC contract", {
  td <- tempfile(); dir.create(td)
  probes <- paste0("cg", seq_len(10))
  write.csv(data.frame(probe = c("intercept", probes),
                       coefficient = c(0, rep(1, length(probes)))),
            file.path(td, "Hannum2013.csv"), row.names = FALSE)
  beta <- matrix(0.5, nrow = length(probes), ncol = 3,
                 dimnames = list(probes, c("S1", "S2", "S3")))
  beta[1, "S2"] <- NA_real_
  age <- c(S1 = 40, S2 = NA, S3 = 60)
  fit <- compute_clock(beta, "Hannum2013", chronAge = age,
                       tissue = "whole blood", platform = "450K",
                       missing_policy = "dwr", resource_dir = td)
  expect_equal(nrow(fit$compatibility), ncol(beta))
  expect_identical(fit$compatibility$sample_id, colnames(beta))
  expect_true(all(c("sample_coverage", "rescue_method", "n_imputed") %in% names(fit$qc)))
  expect_true(all(c("score", "score_unit", "validation_tier", "resource_hash") %in%
                    names(fit$compatibility)))
  expect_equal(fit$compatibility$age_status[[2L]], "AGE_UNKNOWN")
  expect_equal(fit$compatibility$rescue_method[[2L]], "dwr")
  expect_equal(fit$eaa$DeltaAge_status[[2L]], "NOT_COMPUTABLE_MISSING_CLOCK_OR_AGE")
})

test_that("compute_clocks has exactly samples times clocks compatibility rows", {
  td <- tempfile(); dir.create(td)
  for (id in c("Hannum2013", "Weidner2014")) {
    write.csv(data.frame(probe = c("intercept", "cg1"), coefficient = c(0, 1)),
              file.path(td, paste0(id, ".csv")), row.names = FALSE)
  }
  beta <- matrix(c(0.2, 0.4), nrow = 1,
                 dimnames = list("cg1", c("S1", "S2")))
  fit <- compute_clocks(beta, c("Hannum2013", "Weidner2014"),
                        tissue = "blood", platform = "450K",
                        resource_dir = td)
  expect_equal(nrow(fit@compatibility), 4L)
  expect_equal(as.integer(table(fit@compatibility$clock_id)), c(2L, 2L))
})

test_that("row-mean rescue is not mislabeled as a strict pass", {
  td <- tempfile(); dir.create(td)
  probes <- paste0("cg", seq_len(10))
  write.csv(data.frame(probe = c("intercept", probes),
                       coefficient = c(0, rep(1, 10))),
            file.path(td, "Hannum2013.csv"), row.names = FALSE)
  beta <- matrix(0.5, nrow = 10, ncol = 3,
                 dimnames = list(probes, c("S1", "S2", "S3")))
  beta[1, "S2"] <- NA_real_
  fit <- compute_clock(beta, "Hannum2013", missing_policy = "row_mean",
                       tissue = "blood", platform = "450K", resource_dir = td)
  expect_equal(fit$qc$status[[2L]], "QC_IMPUTED_PASS")
  expect_equal(fit$qc$rescue_method[[2L]], "row_mean")
  expect_equal(fit$qc$missing_rate[[2L]], 0.1)
  expect_equal(fit$qc$n_imputed[[2L]], 1L)
})

test_that("hard coverage gates remain red at the sample level", {
  comp <- compatibility_index(
    "Zhang_BLUP2019", sample_ids = c("ok", "low"), tissue = "blood",
    platform = "450K", chronAge = c(50, 50), coverage = c(0.8, 0.6),
    sample_coverage = c(0.8, 0.6), effective_weight_coverage = c(0.8, 0.6),
    qc_status = "QC_STRICT_PASS"
  )
  expect_false(comp$hard_fail[[1L]])
  expect_true(comp$hard_fail[[2L]])
  expect_equal(comp$traffic_light[[2L]], "RED")
  expect_match(comp$warning_codes[[2L]], "HARD_COVERAGE_GATE")
})

test_that("accepted compatibility vocabularies are inspectable", {
  vocab <- compatibility_vocabularies()
  expect_true(all(c("tissue", "platform") %in% names(vocab)))
  expect_true(all(c("EPICv1", "EPICv2") %in% vocab$platform$canonical))
  expect_true(all(c("blood", "cord_blood", "placenta") %in% vocab$tissue$canonical))
})

test_that("unvalidated model contexts cannot be labeled green", {
  comp <- compatibility_index(
    "Hannum2013", sample_ids = "S1", tissue = "blood", platform = "450K",
    chronAge = 50, coverage = 1, sample_coverage = 1,
    effective_weight_coverage = 1, qc_status = "QC_STRICT_PASS",
    validation_tier = "C"
  )
  expect_equal(comp$traffic_light, "UNVERIFIED")
  expect_equal(comp$calibration_state, "RULE_BASED_NOT_CALIBRATED_PROBABILITY")
})
