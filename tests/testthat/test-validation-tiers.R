test_that("all clocks expose explicit scientific validation tiers", {
  catalog <- clock_catalog()
  expect_equal(nrow(catalog), 71L)
  expect_true(all(c("validation_tier", "equivalence_state") %in% names(catalog)))
  expect_false(anyNA(catalog$validation_tier))
  expect_setequal(unique(catalog$validation_tier), c("A", "C", "D"))
  expect_setequal(catalog$clock_id[catalog$validation_tier == "A"],
                  c("AltumAge", "EpiTOC1", "EpiTOC2", "GlobalClock160", "GlobalClock12"))
  expect_setequal(catalog$clock_id[catalog$validation_tier == "D"],
                  c("GPAge10", "GPAge30", "GPAge71"))
  expect_equal(sum(catalog$equivalence_state == "INTERNAL_FORMULA_EQUIVALENT_ONLY"), 16L)
  expect_equal(sum(catalog$equivalence_state == "AUTHORITATIVE_OUTPUT_PENDING"), 47L)
})

test_that("validation tier can propagate into result contracts", {
  info <- clock_info("Horvath2013")
  comp <- compatibility_index("Horvath2013", sample_ids = c("s1", "s2"),
                              tissue = "multi-tissue", platform = "450K",
                              validation_tier = info$validation_tier)
  expect_true(all(comp$validation_tier == "C"))
})
