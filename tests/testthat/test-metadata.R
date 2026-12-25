# =============================================================================
# Patient metadata
# =============================================================================

test_that("values already in English are not reported as untranslated", {
    # X7.
    d <- data.frame(
        patient_id = c("a", "b"),
        infection_focus = c("Pulmonary", "Lunge")
    )
    expect_no_warning(out <- suppressMessages(normalise_patient_columns(d)))
    expect_identical(out$infection_focus, c("Pulmonary", "lung"))
    d2 <- data.frame(patient_id = "c", infection_focus = "Otitis")
    expect_warning(
        suppressMessages(normalise_patient_columns(d2)),
        "not in the translation map, passed through"
    )
})

test_that("a patient table with a row per visit is collapsed to one row per patient", {
    # The lab's export repeats each patient once per visit; joins on patient_id
    # then multiplied every cell. Agreeing rows collapse, blanks fill in.
    f <- withr::local_tempfile(fileext = ".csv")
    writeLines(
        c(
            "Patient ID,Time point,Age,Sex",
            "P1,d0,70,Male",
            "P1,d3,,Male",
            "P2,d0,55,Female"
        ),
        f
    )
    pt <- suppressMessages(suppressWarnings(load_patient_table(f)))
    expect_identical(nrow(pt), 2L)
    expect_identical(as.numeric(pt$age_years[pt$patient_id == "P1"]), 70)
    # rows that disagree are a conflict, named
    writeLines(
        c("Patient ID,Time point,Age,Sex", "P1,d0,70,Male", "P1,d3,71,Male"),
        f
    )
    expect_error(
        suppressMessages(suppressWarnings(load_patient_table(f))),
        "patient table gives conflicting values.*P1 / age_years"
    )
})
