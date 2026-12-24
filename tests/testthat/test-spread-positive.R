test_that("negatives widened by spreading are counted, real positives are not", {
    withr::local_seed(4)
    n <- 20000
    a <- ifelse(stats::runif(n) < 0.5, 50000, 0) + stats::rnorm(n, sd = 100)
    # b: spread from a at SS = 2 (variance 4 per unit of a), 5% true positives
    tp <- stats::runif(n) < 0.05
    b <- stats::rnorm(n, sd = sqrt(100^2 + 4 * pmax(a, 0))) +
        ifelse(tp, 20000, 0)
    x <- cbind(A = a, B = b)
    ssm <- data.frame(
        source_marker = "A",
        receiver_marker = "B",
        ss = 2,
        ss_scatter_matched = NA
    )
    thr <- c(A = 10000, B = 300)
    r <- spread_positive_check(
        x,
        thr,
        ssm,
        masks = list(dp = a > 10000 & b > 300, an = a < 10000),
        spec = list(dp = list(A = "above", B = "above"), an = list(A = "below"))
    )
    all <- r[r$population == "CD45+", ]
    false_pos <- b > 300 & !tp
    # of the spread negatives above the cut, those within 2 SD: all but 2.3% of
    # a's half
    expect_equal(
        all$n_within_spread,
        sum(
            b > 300 &
                b < 300 + 2 * sqrt(4 * pmax(a - stats::median(a[a < 1e4]), 0))
        )
    )
    expect_gt(all$n_within_spread / sum(false_pos), 0.85)
    expect_lt(sum(tp) - (all$n_positive - sum(false_pos)), 5)
    expect_identical(r$main_source[r$population == "dp"], "A")
    expect_identical(r$required, c(NA, TRUE, FALSE))
    expect_lt(r$pct_within_spread[r$population == "an"], 12)
    # a source without a cut still spreads
    u <- spread_positive_check(x, thr["B"], ssm)
    expect_equal(u$n_within_spread, all$n_within_spread, tolerance = 0.02)
    expect_null(spread_positive_check(
        x,
        thr,
        transform(ssm, source_marker = "Z")
    ))
})
