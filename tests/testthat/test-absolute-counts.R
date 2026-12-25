# =============================================================================
# Absolute concentrations from a blood count
# =============================================================================

test_that("a WBC coefficient of variation is read per sample, as a fraction", {
    # C8.
    pts <- data.frame(patient_id = c("P1", "P2"), wbc_cv = c("5", "0.08"))
    smap <- data.frame(
        sample_id = c("s1", "s2", "s3"),
        patient_id = c("p1", "P2", "P3")
    )
    cv <- sample_wbc_cv(pts, smap)
    expect_equal(unname(cv[c("s1", "s2")]), c(0.05, 0.08))
    expect_false("s3" %in% names(cv))
    expect_length(sample_wbc_cv(NULL, smap), 0L)
})
