globalclock_example <- function(file = "GSE243529_beta.csv") {
  skip_if_not_installed("MethylOmniData", "0.4.0")
  x <- utils::read.csv(system.file("extdata", "globalclock_validation",
    file, package = "MethylOmni"), check.names = FALSE)
  ids <- x$sample_id
  x <- t(as.matrix(x[, -1, drop = FALSE]))
  colnames(x) <- ids
  x
}

globalclock_complete <- function(n = 8L) {
  skip_if_not_installed("MethylOmniData", "0.4.0")
  probes <- unique(c(load_clock_weights("GlobalClock160")$probe[-1],
                    load_clock_weights("GlobalClock12")$probe[-1]))
  set.seed(20261007)
  matrix(stats::runif(length(probes) * n, .1, .9), length(probes), n,
         dimnames = list(probes, paste0("sample_", seq_len(n))))
}

test_that("GlobalClock agrees with the author implementation on public arrays", {
  expected <- utils::read.csv(system.file("extdata", "globalclock_validation",
    "author_predictions.csv", package = "MethylOmni"))
  for (file in c("GSE243529_beta.csv", "GSE243529_masked_beta.csv")) {
    x <- globalclock_example(file)
    for (id in c("GlobalClock160", "GlobalClock12")) {
    for (policy in c("strict", "training_median")) {
      ans <- compute_clock(x, id, missing_policy = policy)
      e <- expected[expected$clock_id == id & expected$missing_policy == policy & expected$input_file == file, ]
      e <- e[match(colnames(x), e$sample_id), ]
      expect_identical(is.finite(unname(ans$score)), is.finite(e$prediction))
      ok <- is.finite(e$prediction)
      if (any(ok)) expect_lte(max(abs(ans$score[ok] - e$prediction[ok])), 1e-8)
      expect_equal(ans$qc$sample_coverage, e$observed_cpg_fraction, tolerance = 1e-14)
      expect_equal(ans$qc$effective_weight_coverage, e$observed_abs_weight_fraction,
                   tolerance = 1e-14)
      expect_equal(ans$provenance$validation_tier, "A")
    }
    }
  }
})

test_that("frozen training medians distinguish probe and absolute-weight coverage", {
  x <- globalclock_complete()
  w <- load_clock_weights("GlobalClock12")[-1, ]
  low <- w$probe[order(abs(w$coefficient))[1:2]]
  high <- w$probe[which.max(abs(w$coefficient))]
  masked <- x
  masked[low, 1] <- NA_real_
  masked[high, 2] <- NA_real_
  masked[w$probe[order(abs(w$coefficient))[1:3]], 3] <- NA_real_
  masked[w$probe, 4] <- NA_real_
  strict <- compute_clock(masked, "GlobalClock12")
  expect_true(all(is.na(strict$score[1:4])))
  rescued <- compute_clock(masked, "GlobalClock12", missing_policy = "training_median")
  filled <- masked[w$probe, 1]
  filled[is.na(filled)] <- w$training_median[is.na(filled)]
  expect_equal(unname(rescued$score[1]), -7.554587457206566 + sum(w$coefficient * filled),
               tolerance = 1e-12)
  expect_true(all(is.na(rescued$score[2:4])))
  expect_equal(rescued$qc$n_imputed[1:4], c(2L, 0L, 0L, 0L))
  expect_equal(rescued$qc$missing_probe_count[1:4], c(2L, 1L, 3L, 12L))
  expect_equal(rescued$qc$rescue_method[1], "training_median")
  expect_true(all(rescued$compatibility$hard_fail[2:4]))
  structural <- compute_clock(x[!rownames(x) %in% low, , drop = FALSE],
    "GlobalClock12", missing_policy = "training_median")
  expect_true(all(is.finite(structural$score)))
  expect_equal(coverage_report(x[!rownames(x) %in% low, ], "GlobalClock12")$coverage, 10 / 12)
  expect_equal(structural$qc$n_imputed, rep(2L, ncol(x)))
  alone <- compute_clock(masked[, 1, drop = FALSE], "GlobalClock12", missing_policy = "training_median")
  expect_equal(alone$score[[1]], rescued$score[[1]], tolerance = 1e-12)
})

test_that("training-median thresholds include their exact boundaries", {
  td <- tempfile(); dir.create(td)
  w <- data.frame(probe = c("(Intercept)", paste0("cg", 1:5)),
    coefficient = c(2, 1, 1, 1, 1, 6), training_median = c(NA, rep(.5, 5)))
  utils::write.csv(w, file.path(td, "GlobalClock160.csv"), row.names = FALSE)
  x <- matrix(.25, 5, 3, dimnames = list(paste0("cg", 1:5), c("boundary", "low_cpg", "low_weight")))
  x[1, 1] <- NA; x[1:2, 2] <- NA; x[5, 3] <- NA
  ans <- compute_clock(x, "GlobalClock160", missing_policy = "training_median", resource_dir = td)
  expect_equal(ans$qc$sample_coverage[1], .8)
  expect_equal(ans$qc$effective_weight_coverage[1], .9)
  expect_equal(ans$score[[1]], 4.75)
  expect_true(all(is.na(ans$score[2:3])))
  expect_equal(ans$provenance$resource_id, "user_supplied")
  expect_equal(ans$provenance$validation_tier, "C")
})

test_that("GlobalClock EAA is cohort-based and invariant to sample chunks", {
  x <- globalclock_complete()
  age <- stats::setNames(seq(30, 72, length.out = ncol(x)), colnames(x))
  age[2] <- NA
  ids <- c("GlobalClock160", "GlobalClock12")
  full <- compute_clocks(x, ids, chronAge = age)
  chunked <- compute_clocks(x, ids, chronAge = age, batch_size = 2)
  expect_equal(full@scores, chunked@scores, tolerance = 1e-12)
  expect_equal(full@eaa, chunked@eaa, tolerance = 1e-12)
  for (id in ids) {
    e <- full@eaa[full@eaa$clock_id == id, ]
    ok <- is.finite(age)
    expect_equal(e$DeltaAge[ok], full@scores[[id]][ok] - unname(age[ok]))
    expect_equal(e$ResidualEAA[ok], unname(stats::residuals(stats::lm(full@scores[[id]][ok] ~ age[ok]))))
    expect_lt(abs(sum(e$ResidualEAA[ok])), 1e-10)
    expect_lt(abs(sum(e$ResidualEAA[ok] * age[ok])), 1e-8)
    expect_equal(e$DeltaAge_status[2], "NOT_COMPUTABLE_MISSING_CLOCK_OR_AGE")
    expect_true(all(is.finite(e$clockAge)))
  }
  shuffled <- compute_clocks(x[, 8:1], ids, chronAge = age, reorder_covariates = TRUE)
  expect_equal(shuffled@scores$GlobalClock160[8:1], full@scores$GlobalClock160)
  one <- compute_clock(x[, 1, drop = FALSE], ids[1], chronAge = age[1])
  expect_true(is.finite(one$eaa$DeltaAge))
  expect_true(is.na(one$eaa$ResidualEAA))
  constant <- compute_clock(x, ids[1], chronAge = stats::setNames(rep(50, ncol(x)), colnames(x)))
  expect_true(all(is.na(constant$eaa$ResidualEAA)))
  cells <- matrix(seq_len(ncol(x) * 2), ncol(x), 2,
    dimnames = list(colnames(x), c("cell_A", "cell_B")))
  cells[, 1] <- c(.1, .3, .2, .4, .25, .5, .35, .15)
  cells[, 2] <- c(.3, .4, .2, .6, .1, .5, .7, .2)
  e <- compute_eaa(stats::setNames(full@scores$GlobalClock12, colnames(x)),
    stats::setNames(seq(30, 72, length.out = ncol(x)), colnames(x)), cellCounts = cells, method = "IEAA")
  expect_true(all(is.finite(e$IEAA)))
})

test_that("failed GlobalClock samples retain EAA states and scoring context", {
  x <- globalclock_complete(4)
  age <- stats::setNames(c(30, 40, 50, 60), colnames(x))
  w <- load_clock_weights("GlobalClock12")[-1, ]
  x[w$probe, ] <- NA_real_
  ans <- compute_clock(x, "GlobalClock12", chronAge = age)
  expect_equal(nrow(ans$eaa), 4)
  expect_true(all(is.na(ans$eaa$DeltaAge)))
  expect_true(all(ans$eaa$scoring_status == "QC_NO_FINITE_REQUIRED_PROBES"))
  x <- globalclock_complete(4)
  x[w$probe[which.min(abs(w$coefficient))], 1] <- NA
  rescued <- compute_clock(x, "GlobalClock12", chronAge = age, missing_policy = "training_median")
  expect_equal(rescued$eaa$rescue_method[1], "training_median")
  expect_equal(rescued$eaa$n_imputed[1], 1L)
})

test_that("unsupported policies remain local to the selected model", {
  x <- globalclock_complete()
  ans <- compute_clocks(x, c("GlobalClock160", "GlobalClock12"), missing_policy = "dwr")
  expect_true(all(is.na(ans@scores$GlobalClock160)))
  expect_true(all(ans@qc$status == "NOT_COMPUTABLE_UNSUPPORTED_MISSING_POLICY"))
  mixed <- compute_clocks(x, c("GlobalClock12", "Hannum2013"), missing_policy = "training_median")
  expect_true(all(is.finite(mixed@scores$GlobalClock12)))
  expect_true(all(is.na(mixed@scores$Hannum2013)))
  expect_true(all(mixed@compatibility$hard_fail[mixed@compatibility$clock_id == "Hannum2013"]))
  filtered <- epiMarker(x[!rownames(x) %in% load_clock_weights("GlobalClock160")$probe[2], ],
    clockNames = c("GlobalClock160", "GlobalClock12"), minCoverage = 1, verbose = FALSE)
  expect_false("GlobalClock160" %in% names(filtered@scores))
})
