# Reads as run_cyraven() holds them after compensation: the stored matrix goes
# through maybe_compensate(), so the status strings are the ones a run writes.
comp_read <- function(
    sp = NULL,
    date = "01-MAR-2024",
    keywords = list(),
    external = NULL
) {
    ex <- matrix(
        stats::rnorm(30),
        ncol = 3,
        dimnames = list(NULL, c("A", "B", "C"))
    )
    kw <- c(
        list(`$DATE` = date),
        if (!is.null(sp)) list(`$SPILLOVER` = sp),
        keywords
    )
    out <- suppressMessages(maybe_compensate(ex, kw, external = external))
    list(
        sample_id = "x",
        file = "x.fcs",
        exprs = out,
        keywords = kw,
        compensation = attr(out, "compensation"),
        spillover = attr(out, "spillover")
    )
}
spill3 <- function(ab = 0.1, ba = 0.02) {
    m <- diag(3)
    m[1, 2] <- ab
    m[2, 1] <- ba
    colnames(m) <- c("A", "B", "C")
    m
}

test_that("a matrix with no off-diagonal value is not reported as compensation", {
    r <- comp_read(spill3(0, 0))
    expect_match(r$compensation, "^no effect")
    st <- compensation_status(list(s1 = r))
    expect_identical(st$status, "no effect")
    # SpectroFlo's placeholder, one coefficient of 1e-06, beside its declaration
    expect_identical(
        compensation_status(list(s1 = comp_read(spill3(1e-6, 0))))$status,
        "no effect"
    )
    u <- compensation_status(list(
        s1 = comp_read(
            spill3(1e-6, 0),
            keywords = list(`$P1TYPE` = "Unmixed_Fluorescence")
        )
    ))
    expect_identical(u$status, "declared unmixed")
    expect_identical(u$flags, "")
    expect_match(st$flags, "no off-diagonal values")
    # such a file was gated as stored, which is what its Gating-ML must say
    expect_identical(
        cyRAVEN:::gating_ml_compensation(list(s1 = r)),
        "uncompensated"
    )
})

test_that("each way a file can arrive has its own status", {
    sing <- matrix(1, 3, 3, dimnames = list(NULL, c("A", "B", "C")))
    reads <- list(
        applied = comp_read(spill3()),
        none = comp_read(),
        unmixed = comp_read(
            keywords = list(`$P1TYPE` = "Unmixed_Fluorescence")
        ),
        singular = comp_read(sing),
        supplied = comp_read(spill3(0, 0), external = spill3(0.3)),
        autospectral = comp_read(
            keywords = list(UNMIXINGMETHOD = "AutoSpectral")
        )
    )
    st <- compensation_status(reads)
    expect_identical(st$sample_id, names(reads))
    expect_identical(
        st$status,
        c(
            "applied",
            "unknown",
            "declared unmixed",
            "not applied",
            "applied",
            "declared unmixed"
        )
    )
    expect_equal(st$max_off_diagonal[c(1, 5)], c(0.1, 0.3))
    expect_identical(st$max_pair[1], "A -> B")
    expect_true(all(is.na(st$n_detectors[2:4])))
    expect_null(compensation_status(list()))
})

test_that("implausible coefficients are flagged and plausible ones are not", {
    st <- compensation_status(list(
        ok = comp_read(spill3()),
        neg = comp_read(spill3(0.1, -0.05)),
        big = comp_read(spill3(1.4))
    ))
    expect_identical(st$flags[1], "several matrices on one acquisition date")
    expect_match(st$flags[2], "negative coefficient")
    expect_match(st$flags[3], "coefficient above 1")
    expect_identical(st$n_negative, c(0L, 1L, 0L))
    one <- compensation_status(list(ok = comp_read(spill3())))
    expect_identical(one$flags, "")
})

test_that("matrices are compared between files with the same detectors", {
    # two days, one matrix each: different matrices are expected, not flagged
    st <- compensation_status(list(
        a = comp_read(spill3(0.10)),
        b = comp_read(spill3(0.10)),
        c = comp_read(spill3(0.10)),
        d = comp_read(spill3(0.16), date = "02-MAR-2024")
    ))
    expect_identical(st$matrix_id, c(1L, 1L, 1L, 2L))
    expect_equal(st$max_diff_from_median, c(0, 0, 0, 0.06))
    expect_identical(st$max_diff_pair[4], "A -> B")
    expect_true(all(st$flags == ""))
    # the same two matrices on one day are
    st <- compensation_status(list(
        a = comp_read(spill3(0.10)),
        d = comp_read(spill3(0.16))
    ))
    expect_true(all(grepl(
        "several matrices on one acquisition date",
        st$flags
    )))
    # one matrix written twice with different precision is one matrix
    st <- compensation_status(list(
        a = comp_read(spill3(0.123456789)),
        b = comp_read(spill3(0.123457), date = "11-MAR-2024"),
        c = comp_read()
    ))
    expect_identical(st$matrix_id, c(1L, 1L, NA))
    # used on two dates, ten days apart
    expect_identical(st$matrix_n_dates, c(2L, 2L, NA))
    expect_identical(st$matrix_span_days, c(10L, 10L, NA))
})
