# =============================================================================
# Agreement with manual gating
# =============================================================================

test_that("agreement statistics match their definitions", {
    # M7.
    set.seed(3)
    sids <- sprintf("s%d", 1:10)
    man <- 20 + stats::rnorm(10, 0, 4)
    freq <- data.frame(
        sample_id = sids,
        population = "T cells",
        pct_of_cd45_pos = man + 1 + stats::rnorm(10, 0, 0.5),
        stringsAsFactors = FALSE
    )
    mf <- tempfile(fileext = ".csv")
    utils::write.csv(
        data.frame(
            sample_id = c(sids, "s1"),
            population = c(rep("CD3+", 10), "CD4+"),
            percent = c(man, 5),
            parent = c(rep("CD45+", 10), "CD3+")
        ),
        mf,
        row.names = FALSE
    )
    mp <- tempfile(fileext = ".csv")
    utils::write.csv(
        data.frame(manual_population = "CD3+", cyraven_population = "T cells"),
        mp,
        row.names = FALSE
    )
    ag <- manual_agreement(freq, read_manual_frequencies(mf, mp))
    p <- ag$populations
    d <- freq$pct_of_cd45_pos - man
    expect_equal(p$bias, mean(d))
    expect_equal(p$loa_high - p$loa_low, 2 * 1.96 * stats::sd(d))
    expect_equal(p$median_abs_error, stats::median(abs(d)))
    expect_lt(p$lin_ccc, 1)
    expect_gt(p$lin_ccc, 0.5)
    expect_equal(lin_ccc(1:5, 1:5), 1)
    expect_true("CD4+" %in% ag$unmatched$manual_population)
    expect_match(
        ag$unmatched$reason[ag$unmatched$manual_population == "CD4+"],
        "parent is not CD45"
    )
})
