# A source with 30% bright positives and a receiver with 20% true positives,
# compensated with an error `e` (the fraction of the source left in, or taken
# out of, the receiver), on arcsinh with cofactor 150. `offset` moves the
# receiver background of the source-positive cells, as a different cell type
# with a different background would, without any dependence on intensity.
spill_sim <- function(e, n = 12000, seed = 1, coexpress = FALSE, offset = 0) {
    set.seed(seed)
    pos <- stats::runif(n) < 0.3
    src <- ifelse(
        pos,
        stats::rlnorm(n, log(30000), 0.5),
        stats::rnorm(n, 0, 300)
    )
    rp <- if (coexpress) pos else stats::runif(n) < 0.2
    rec <- ifelse(
        rp,
        stats::rlnorm(n, log(5000), 0.4),
        stats::rnorm(n, 0, 300)
    ) +
        e * src
    rec[pos & !rp] <- rec[pos & !rp] + offset
    cf <- 150
    list(
        tm = cbind(SRC = asinh(src / cf), REC = asinh(rec / cf)),
        thr = c(SRC = asinh(3000 / cf), REC = asinh(1500 / cf)),
        inv = function(y, m) sinh(y) * cf
    )
}
pair_row <- function(s) {
    r <- cyRAVEN:::residual_spillover_pairs(s$tm, s$thr, inv = s$inv)
    r[r$source == "SRC" & r$receiver == "REC", ]
}

test_that("the residual slope recovers the compensation error in either direction", {
    for (e in c(-0.02, 0, 0.02)) {
        r <- pair_row(spill_sim(e))
        expect_lt(abs(r$residual_slope - e), 0.002)
        expect_gt(r$coverage, 0.7) # receiver signal leaves with the slope
    }
})

test_that("over-compensation crosses CompensAID's SSI rule, correct compensation does not", {
    expect_lt(pair_row(spill_sim(-0.02))$ssi_last_segment, -1)
    expect_lt(abs(pair_row(spill_sim(0))$ssi_last_segment), 0.5)
})

test_that("over-compensation is a trend among the source-positives, a background offset is not", {
    z <- function(r) r$slope_within_positives / r$slope_within_positives_se
    oc <- pair_row(spill_sim(-0.02))
    expect_lt(z(oc), -1.96)
    expect_lt(abs(oc$slope_within_positives + 0.02), 0.003)
    off <- pair_row(spill_sim(0, offset = -1500))
    expect_lt(off$ssi_last_segment, -1) # SSI alone would flag it
    expect_lt(off$ssi_first_segment, -1) # the same in every segment
    expect_lt(abs(z(off)), 1.96)
})

test_that("verdicts read the two directions differently", {
    v <- cyRAVEN:::residual_spillover_verdict
    # coverage never excuses it
    expect_equal(v(-1.3, 0.05, -5), "too much subtracted")
    expect_equal(
        v(-1.3, 0.8, 0.4),
        "lower background without a trend: cell type, not an error"
    )
    expect_equal(
        v(-1.3, 0.8, NA),
        "lower background without a trend: cell type, not an error"
    )
    expect_equal(v(1.3, 0.05, 6), "not identifiable: co-expression")
    expect_equal(v(1.3, 0.8, 6), "too little subtracted, or co-expression")
    expect_equal(
        v(1.3, 0.8, -0.7),
        "higher background without a trend: cell type, not an error"
    )
    expect_equal(v(0.4, 0.8), "no residual")
    expect_equal(v(NA, 0.8), "not measurable")
})

test_that("co-expression leaves coverage low", {
    r <- pair_row(spill_sim(0, coexpress = TRUE))
    expect_lt(r$coverage, 0.10)
})

test_that("the band is CompensAID's: 10% of half the populated range", {
    set.seed(3)
    tm <- cbind(a = stats::runif(5000, 0, 6), b = stats::runif(5000, 0, 6))
    # Unit bins over 0..6; the highest populated bin's ceiling mid is 6.
    expect_equal(cyRAVEN:::ssi_band(tm), 0.10 * 6 / 2)
})

test_that("segments are merged from the top down until each holds the minimum", {
    # 200 negatives, positives with only 10 events in the top quarter: the top
    # segment merges with the next one down.
    set.seed(4)
    xs <- c(
        stats::rnorm(200, 0, 0.2),
        stats::runif(300, 3, 6),
        stats::runif(10, 8.5, 9)
    )
    ys <- stats::rnorm(length(xs), 0, 0.3)
    s <- cyRAVEN:::ssi_pair(
        xs,
        ys,
        cut_s = 2,
        cut_r = 5,
        d = 0.3,
        min_events = 50L
    )
    expect_gte(s$n_pos_last, 50L)
    expect_true(is.finite(s$ssi))
    # Too few positives at all: not measurable.
    s2 <- cyRAVEN:::ssi_pair(
        xs[1:230],
        ys[1:230],
        cut_s = 2,
        cut_r = 5,
        d = 0.3
    )
    expect_true(is.na(s2$ssi))
})

test_that("Huber regression ignores gross outliers", {
    set.seed(6)
    x <- stats::runif(500, 0, 100)
    y <- 2 + 0.5 * x + stats::rnorm(500)
    y[1:25] <- y[1:25] + 200
    b <- cyRAVEN:::huber_line(x, y)
    expect_equal(b[2], 0.5, tolerance = 0.02)
    expect_true(is.finite(b[3]) && b[3] > 0)
})

test_that("a marker without an inverse costs only its own pairs", {
    s <- spill_sim(-0.02)
    tm <- cbind(s$tm, OTHER = s$tm[, "REC"])
    thr <- c(s$thr, OTHER = s$thr[["REC"]])
    inv <- function(y, m) {
        if (m == "OTHER") stop("no parameters") else s$inv(y, m)
    }
    r <- cyRAVEN:::residual_spillover_pairs(tm, thr, inv = inv)
    expect_true(is.finite(r$residual_slope[
        r$source == "SRC" & r$receiver == "REC"
    ]))
    expect_true(is.na(r$residual_slope[
        r$source == "SRC" & r$receiver == "OTHER"
    ]))
})

test_that("scatter is not screened", {
    s <- spill_sim(0)
    tm <- cbind(s$tm, `SSC-A` = s$tm[, "SRC"])
    r <- cyRAVEN:::residual_spillover_pairs(
        tm,
        c(s$thr, `SSC-A` = 1),
        inv = s$inv
    )
    expect_false(any(c(r$source, r$receiver) == "SSC-A"))
})
