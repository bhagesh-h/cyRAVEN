# The explanation of every column, and the word the report uses for what was
# done to the data.

test_that("a spectral instrument is unmixed, a matrix is compensation", {
    f <- cyRAVEN:::separation_method
    expect_equal(
        f(
            c("unknown", "applied", "declared unmixed", "unknown"),
            c("LE-ID7000E", "LSRFortessa", NA, "LSRFortessa")
        ),
        c("unmixing", "compensation", "unmixing", "not known")
    )
    w <- cyRAVEN:::separation_word
    expect_equal(w(c("unmixing", "unmixing")), "unmixing")
    expect_equal(w("compensation"), "compensation")
    for (m in list(NULL, "not known", c("unmixing", "compensation"))) {
        expect_equal(w(m), "compensation or unmixing")
    }
    expect_equal(
        cyRAVEN:::sep_text("@@Sep@@ is right; the @@SEP@@", "unmixing"),
        "Unmixing is right; the unmixing"
    )
})

test_that("every explanation is found, the one of the file before the general one", {
    d <- cyRAVEN:::column_descriptions()
    expect_gt(length(d), 700L)
    expect_false(anyDuplicated(names(d)) > 0L)
    expect_true(all(nzchar(d)))
    n <- function(f, cn) cyRAVEN:::report_column_note(f, cn)
    expect_match(n("thresholds_used.csv", "source"), "How the cut was placed")
    expect_match(n("spreading_pairs.csv", "source"), "bright dye")
    expect_identical(
        n("spreading_pairs_panel_2.csv", "source"),
        n("spreading_pairs.csv", "source")
    )
    expect_match(
        n("population_composition.csv", "pct_pos_CD4"),
        "positive for CD4"
    )
    expect_match(
        n("population_composition.csv", "pct_Control"),
        "cells of Control"
    )
    expect_identical(n("thresholds_used.csv", "no_such_column"), "")
    # no file section for a table nobody documents, which a typing error would
    # be
    files <- unique(sub("\r.*$", "", names(d)))
    known <- vapply(
        setdiff(files, "*"),
        function(f) nzchar(cyRAVEN:::report_table_note(f)),
        NA
    )
    expect_identical(names(known)[!known], character(0))
})

test_that("the report explains the columns and says unmixing for spectral data", {
    d <- withr::local_tempdir()
    w <- function(x, f) utils::write.csv(x, file.path(d, f), row.names = FALSE)
    w(
        data.frame(sample_id = "S1", method = "unmixing", status = "unknown"),
        "compensation_status.csv"
    )
    w(
        data.frame(
            sample_id = "S1",
            n_over_subtracted = 2L,
            verdict = "check: too much subtracted"
        ),
        "unmixing_qc.csv"
    )
    r <- suppressMessages(write_run_report(d))
    h <- paste(readLines(r, warn = FALSE), collapse = "\n")
    expect_match(
        h,
        "Cut sources, spillover spreading and unmixing",
        fixed = TRUE
    )
    expect_match(
        h,
        "<dt>n_over_subtracted</dt><dd>Pairs in which too much signal",
        fixed = TRUE
    )
    expect_false(grepl("@@SEP@@|@@Sep@@", h))
    w(
        data.frame(
            sample_id = "S1",
            method = "compensation",
            status = "applied"
        ),
        "compensation_status.csv"
    )
    h <- paste(
        readLines(suppressMessages(write_run_report(d)), warn = FALSE),
        collapse = "\n"
    )
    expect_match(h, "spillover spreading and compensation", fixed = TRUE)
})
