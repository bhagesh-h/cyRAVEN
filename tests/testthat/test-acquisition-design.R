test_that("FCS dates parse in the spellings writers use, independent of locale", {
    d <- cyRAVEN:::parse_fcs_date(c(
        "23-JUN-2019",
        "05-oct-2019",
        "26-Nov-16",
        "2024-02-25",
        "2024-02-25T10:00:00",
        "31-FEB-2026",
        "yesterday",
        NA
    ))
    expect_equal(
        format(d[1:5]),
        c("2019-06-23", "2019-10-05", "2016-11-26", "2024-02-25", "2024-02-25")
    )
    expect_true(all(is.na(d[6:8])))
})

# A confounded shape: controls early, a mixed group overlapping them on a few
# days, a late group acquired after the last control and never beside one.
confounded_like <- function() {
    dates <- c(
        h1 = "26-NOV-2016",
        h2 = "26-NOV-2016",
        h3 = "08-JUN-2017",
        h4 = "25-SEP-2017",
        h5 = "10-MAY-2018",
        d1 = "03-JUL-2017",
        d2 = "25-SEP-2017",
        d3 = "25-SEP-2017",
        d4 = "10-MAY-2018",
        c1 = "06-JUN-2018",
        c2 = "14-SEP-2018",
        c3 = "22-FEB-2019"
    )
    grp <- setNames(
        rep(c("Healthy", "Mixed", "Late"), c(5, 4, 3)),
        names(dates)
    )
    list(dates = dates, grp = grp)
}

test_that("a group sharing no day with the reference is named, with its date range", {
    k <- confounded_like()
    ad <- acquisition_design(k$dates, group_of = k$grp, reference = "Healthy")
    ck <- ad$checks
    sh <- ck[ck$check == "shared_dates", ]
    expect_equal(sh$value[sh$subject == "Late vs Healthy"], 0)
    expect_equal(sh$value[sh$subject == "Mixed vs Healthy"], 2)
    expect_match(
        sh$statement[sh$subject == "Late vs Healthy"],
        "share no acquisition date"
    )
    out <- ck[ck$check == "outside_reference_dates", ]
    expect_equal(out$subject, "Late")
    expect_match(
        out$statement,
        "every sample of Late was acquired after the last sample of Healthy \\(2018-05-10\\)"
    )

    tab <- ad$table
    expect_equal(
        tab$acquisition_date,
        sort(unique(format(cyRAVEN:::parse_fcs_date(k$dates))))
    )
    expect_equal(sum(tab$n_samples), 12L)
    expect_equal(tab$group_Healthy[tab$acquisition_date == "2017-09-25"], 1L)
    expect_equal(tab$group_Mixed[tab$acquisition_date == "2017-09-25"], 2L)
    expect_false("declared_batch_spans_dates" %in% ck$check)
})

test_that("without a reference group every pair is checked", {
    k <- confounded_like()
    ad <- acquisition_design(k$dates, group_of = k$grp)
    expect_setequal(
        ad$checks$subject[ad$checks$check == "shared_dates"],
        c("Healthy vs Late", "Healthy vs Mixed", "Late vs Mixed")
    )
    expect_false("outside_reference_dates" %in% ad$checks$check)
})

# A well-prefix shape: the sheet's `batch` is a well prefix, one well across
# many days; FMO controls acquired once.
test_that("a declared batch spanning several dates, and distant controls, are reported", {
    dates <- c(
        s1 = "17-JUN-2019",
        s2 = "25-JUN-2019",
        s3 = "19-AUG-2019",
        s4 = "03-OCT-2019",
        s5 = "03-OCT-2019",
        fmo = "10-JUL-2019",
        fs = "10-JUL-2019"
    )
    batch <- c(s1 = "B01", s2 = "B01", s3 = "B01", s4 = "B01", s5 = "B02")
    tp <- c(s1 = "d0", s2 = "d3", s3 = "d0", s4 = "d7", s5 = "d0")
    ctrl <- c(
        s1 = FALSE,
        s2 = FALSE,
        s3 = FALSE,
        s4 = FALSE,
        s5 = FALSE,
        fmo = TRUE,
        fs = TRUE
    )
    ad <- acquisition_design(
        dates,
        is_control = ctrl,
        timepoint_of = tp,
        batch_of = batch,
        batch_name = "batch"
    )
    ck <- ad$checks
    sp <- ck[ck$check == "declared_batch_spans_dates", ]
    expect_equal(sp$value, 4L)
    expect_match(
        sp$statement,
        "'batch' level B01 spans 4 acquisition dates \\(1 of 2 levels"
    )
    cd <- ck[ck$check == "control_date_distance", ]
    expect_equal(cd$value, 85) # 10-JUL to 03-OCT
    expect_match(cd$statement, "controls were acquired on 2019-07-10")
    tab <- ad$table
    expect_equal(tab$n_controls[tab$acquisition_date == "2019-07-10"], 2L)
    expect_equal(tab$n_samples[tab$acquisition_date == "2019-07-10"], 0L)
    expect_equal(
        tab$batch_levels[tab$acquisition_date == "2019-10-03"],
        "B01;B02"
    )
    expect_equal(tab$timepoint_d0[tab$acquisition_date == "2019-10-03"], 1L)
})

test_that("unreadable dates are kept as labels and counted, and no dates give NULL", {
    ad <- acquisition_design(c(a = "23-JUN-2019", b = "run 7", c = "run 7"))
    expect_true("run 7" %in% ad$table$acquisition_date)
    expect_equal(ad$checks$value[ad$checks$check == "dates_unparsed"], 2)
    expect_null(acquisition_design(c(a = NA_character_, b = "")))
})
