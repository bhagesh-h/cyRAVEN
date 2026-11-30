# =============================================================================
# Patient metadata
# =============================================================================

test_that("values already in English are not reported as untranslated", {
  # X7.
  d <- data.frame(patient_id = c("a", "b"), infection_focus = c("Pulmonary", "Lunge"))
  expect_no_warning(out <- suppressMessages(normalise_patient_columns(d)))
  expect_identical(out$infection_focus, c("Pulmonary", "lung"))
  d2 <- data.frame(patient_id = "c", infection_focus = "Urosepsis")
  expect_warning(suppressMessages(normalise_patient_columns(d2)), "not in the translation map, passed through")
})
