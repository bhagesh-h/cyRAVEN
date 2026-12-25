test_that("with one stratum the test is the exact Wilcoxon rank-sum test", {
    y <- c(3.1, 4.7, 5.2, 6.0, 1.2, 2.5, 2.9, 4.1)
    g <- rep(c(TRUE, FALSE), each = 4)
    vt <- cyRAVEN:::van_elteren_test(y, g, rep("d1", 8))
    expect_equal(vt$method, "exact")
    expect_equal(vt$p, stats::wilcox.test(y[g], y[!g], exact = TRUE)$p.value)
    expect_equal(vt$min_p, 2 / choose(8, 4))
})

test_that("the smallest attainable p is reported with three shared days", {
    # Day a: one control and three patients; days b and c:
    # one of each. 4 x 2 x 2 = 16 arrangements, the two extremes give p = 2/16.
    y <- c(1, 2, 3, 4, 1, 2, 1, 2)
    g <- c(FALSE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE)
    s <- c("a", "a", "a", "a", "b", "b", "c", "c")
    vt <- cyRAVEN:::van_elteren_test(y, g, s)
    expect_equal(vt$min_p, 0.125)
    expect_equal(vt$p, 0.125)
})

test_that("Monte Carlo agrees with exact enumeration", {
    set.seed(5)
    y <- stats::rnorm(16)
    g <- rep(c(TRUE, FALSE), 8)
    s <- rep(c("a", "b"), each = 8)
    ex <- cyRAVEN:::van_elteren_test(y, g, s)
    set.seed(9)
    mc <- cyRAVEN:::van_elteren_test(y, g, s, n_perm = 4000L, max_exact = 10L)
    expect_equal(ex$method, "exact")
    expect_match(mc$method, "monte_carlo")
    expect_equal(mc$p, ex$p, tolerance = 0.05)
})

# A day effect and no group effect: day 2 reads 10 points higher for everyone,
# and the patients were mostly acquired on day 2.
day_fixture <- function() {
    ids <- paste0("s", 1:12)
    grp <- setNames(c(rep("Healthy", 6), rep("Patient", 6)), ids)
    day <- setNames(
        c(
            "d1",
            "d1",
            "d1",
            "d1",
            "d2",
            "d2",
            "d1",
            "d2",
            "d2",
            "d2",
            "d2",
            "d2"
        ),
        ids
    )
    set.seed(2)
    val <- 20 + ifelse(day == "d2", 10, 0) + stats::rnorm(12, 0, 0.5)
    freq <- data.frame(
        sample_id = ids,
        population = "T cells",
        pct_of_cd45_pos = val,
        is_control = FALSE,
        qc_status = "pass"
    )
    list(freq = freq, grp = grp, day = day)
}

test_that("a pure day effect vanishes when the comparison is kept within days", {
    f <- day_fixture()
    r <- stats_shared_day_sensitivity(f$freq, f$day, f$grp, "Healthy")
    expect_equal(nrow(r), 1L)
    expect_equal(r$n_days, 2L)
    expect_gt(r$diff_all_samples, 5) # confounded: looks like a big effect
    expect_lt(abs(r$diff_shared_days), 1) # within days: none
    expect_equal(r$n_group_all, 6L)
    expect_equal(r$n_group + r$n_reference, 12L)
})

test_that("a group sharing no day with the reference is named, not tested", {
    f <- day_fixture()
    f$grp[c("s7")] <- "Healthy" # no patient left on d1
    f$day[paste0("s", 1:6)] <- "d1"
    f$day["s7"] <- "d1"
    f$grp <- c(f$grp, s13 = "Late")
    f$day <- c(f$day, s13 = "d9")
    f$freq <- rbind(
        f$freq,
        data.frame(
            sample_id = "s13",
            population = "T cells",
            pct_of_cd45_pos = 25,
            is_control = FALSE,
            qc_status = "pass"
        )
    )
    r <- stats_shared_day_sensitivity(f$freq, f$day, f$grp, "Healthy")
    late <- r[r$comparison == "Late vs Healthy", ]
    expect_equal(late$n_days, 0L)
    expect_match(
        late$note,
        "not separable from acquisition date: Late shares no day with Healthy"
    )
    expect_true(is.na(late$p_shared_days))
    pat <- r[r$comparison == "Patient vs Healthy", ]
    expect_equal(pat$n_days, 0L) # patients now only on d2, controls only on d1
})

test_that("the global random stream is left as it was", {
    f <- day_fixture()
    set.seed(11)
    a <- stats::runif(1)
    set.seed(11)
    invisible(stats_shared_day_sensitivity(
        f$freq,
        f$day,
        f$grp,
        "Healthy",
        max_exact = 1L,
        n_perm = 50L
    ))
    expect_equal(stats::runif(1), a)
})
