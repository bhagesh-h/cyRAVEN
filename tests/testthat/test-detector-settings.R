# =============================================================================
# Detector settings across files
# =============================================================================

fake_read <- function(v, cyt = "X", sn = "1") {
    kw <- list(`$P1V` = v[1], `$P2V` = v[2], `$CYT` = cyt, `$CYTSN` = sn)
    list(
        keywords = kw,
        marker_cols = c(CD3 = 1L, CD4 = 2L),
        scatter_cols = integer(0),
        channel_names = c("FITC-A", "PE-A")
    )
}

test_that("differing voltages between samples and at a control are named", {
    # M1.
    reads <- list(
        a = fake_read(c("500", "600")),
        b = fake_read(c("500", "650")),
        c = fake_read(c("500", "600")),
        ctl = fake_read(c("450", "600"))
    )
    ds <- detector_settings(reads, controls = "ctl")
    expect_true(any(grepl("differ between samples for CD4", ds$notes)))
    expect_true(any(grepl("control ctl .* CD3", ds$notes)))
    expect_false(any(grepl("for CD3:", ds$notes)))
})

test_that("files without voltage keywords are reported as unknown, not consistent", {
    r <- fake_read(c(NA, NA))
    r$keywords$`$P1V` <- NULL
    r$keywords$`$P2V` <- NULL
    ds <- detector_settings(list(a = r, b = r))
    expect_true(any(grepl("could not be compared", ds$notes)))
    two <- detector_settings(list(
        a = fake_read(c("1", "1"), sn = "1"),
        b = fake_read(c("1", "1"), sn = "2")
    ))
    expect_true(any(grepl("2 instruments", two$notes)))
})
