test_that("Theil-Sen recovers a slope and ignores one wild point", {
    x <- 1:11
    y <- 2 * x
    expect_equal(cyRAVEN:::theil_sen_slope(x, y), 2)
    y[11] <- 500
    expect_equal(cyRAVEN:::theil_sen_slope(x, y), 2)
    expect_true(is.na(cyRAVEN:::theil_sen_slope(c(1, 1, 1), c(1, 2, 3))))
})

# Ten controls over 18 months whose CD3 cut rises by 0.03 per 30 days and whose
# CD19 cut is flat; three patients acquired after the last control.
drift_fixture <- function() {
    ctl <- paste0("h", 1:10)
    pat <- paste0("p", 1:3)
    d <- as.Date("2017-11-26") + round(seq(0, 530, length.out = 10))
    dates <- c(
        setNames(d, ctl),
        setNames(as.Date("2019-06-06") + c(0, 100, 260), pat)
    )
    set.seed(1)
    t30 <- as.numeric(dates - min(dates)) / 30
    thr <- rbind(
        data.frame(
            sample_id = names(dates),
            marker = "CD3",
            threshold = 1.5 + 0.03 * t30 + stats::rnorm(13, 0, 0.02)
        ),
        data.frame(
            sample_id = names(dates),
            marker = "CD19",
            threshold = 2.2 + stats::rnorm(13, 0, 0.05)
        )
    )
    thr$is_control <- FALSE
    thr$qc_status <- "pass"
    freq <- data.frame(
        sample_id = names(dates),
        population = "T cells",
        pct_of_cd45_pos = 20 + stats::rnorm(13),
        is_control = FALSE,
        qc_status = "pass"
    )
    grp <- c(setNames(rep("Healthy", 10), ctl), setNames(rep("Late", 3), pat))
    list(dates = dates, thr = thr, freq = freq, grp = grp)
}

test_that("a drift in the reference group is found, a flat marker is not", {
    f <- drift_fixture()
    dot <- drift_over_time(
        f$dates,
        thr = f$thr,
        freq = f$freq,
        group_of = f$grp,
        reference = "Healthy",
        n_boot = 199
    )
    tab <- dot$table
    cd3 <- tab[tab$feature_type == "cut" & tab$marker == "CD3", ]
    cd19 <- tab[tab$feature_type == "cut" & tab$marker == "CD19", ]
    expect_equal(cd3$slope_per_30d, 0.03, tolerance = 0.15)
    expect_true(cd3$interval_excludes_zero)
    expect_gt(cd3$spearman_rho, 0.9)
    expect_lt(abs(cd19$spearman_rho), cd3$spearman_rho)
    expect_equal(cd3$n_samples, 10L) # controls only
    expect_equal(tab$feature_type[1], "cut") # sorted by |change over span|
    expect_equal(tab$marker[1], "CD3")
    # The patients were all acquired after the last control.
    expect_setequal(dot$outside$sample_id, c("p1", "p2", "p3"))
    expect_match(dot$rule, "reference group 'Healthy'")
})

test_that("the global random stream is left as it was", {
    f <- drift_fixture()
    set.seed(7)
    a <- stats::runif(1)
    set.seed(7)
    invisible(drift_over_time(
        f$dates,
        thr = f$thr,
        group_of = f$grp,
        reference = "Healthy",
        n_boot = 20,
        seed = 3
    ))
    expect_equal(stats::runif(1), a)
})

test_that("groups without a reference, or too few dates, describe nothing and say why", {
    f <- drift_fixture()
    r <- drift_over_time(f$dates, thr = f$thr, group_of = f$grp, n_boot = 20)
    expect_null(r$table)
    expect_match(r$reason, "no --reference-group")
    one_day <- setNames(rep(as.Date("2024-01-01"), 13), names(f$dates))
    r2 <- drift_over_time(
        one_day,
        thr = f$thr,
        group_of = f$grp,
        reference = "Healthy"
    )
    expect_null(r2$table)
    expect_match(r2$reason, "distinct acquisition dates")
})

test_that("on a longitudinal sheet only the first visit is used", {
    ids <- paste0("s", 1:12)
    tp <- setNames(rep(c("d0", "d3"), 6), ids)
    sel <- cyRAVEN:::drift_reference_samples(ids, timepoint_of = tp)
    expect_equal(sel$ids, ids[tp == "d0"])
    expect_match(sel$rule, "first visit in sheet order \\('d0'\\)")
    # When the group column is the visit, the reference group already is one.
    g <- tp
    sel2 <- cyRAVEN:::drift_reference_samples(
        ids,
        group_of = g,
        reference = "d0",
        timepoint_of = tp,
        group_is_timepoint = TRUE
    )
    expect_equal(sel2$ids, ids[tp == "d0"])
    expect_false(grepl("first visit", sel2$rule))
})

test_that("a run without groups is described over all its samples", {
    f <- drift_fixture()
    r <- drift_over_time(f$dates, thr = f$thr, n_boot = 20)
    expect_match(r$rule, "no groups")
    expect_gt(nrow(r$table), 0)
    expect_equal(nrow(r$outside), 0)
})
