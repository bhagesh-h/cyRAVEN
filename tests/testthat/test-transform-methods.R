# =============================================================================
# Transform choice and batch correction
# =============================================================================

test_that("logicle parameters follow the automatic rule", {
    # w = (m - log10(t/|r|))/2, where r is a low quantile of the negative
    # values. The numbers are chosen so that the result can be checked by hand.
    withr::local_seed(3)
    x <- c(stats::rnorm(5000, -200, 60), stats::rnorm(5000, 20000, 4000))
    p <- logicle_params_one(x, m = 4.5)
    r <- stats::quantile(x[x < 0], 0.05, names = FALSE)
    expect_equal(p$t, max(x))
    expect_equal(p$w, (4.5 - log10(max(x) / abs(r))) / 2, tolerance = 1e-9)
    expect_gte(p$w, 0)
    expect_lte(p$w, 4.5 / 2)
})

test_that("a channel with no negative values degenerates to log, not an error", {
    # Nothing below zero means there is no negative population for a linear
    # region to rescue. w = 0 is the right answer, not a failure.
    p <- logicle_params_one(abs(stats::rnorm(1000, 5000, 500)), m = 4.5)
    expect_identical(p$w, 0)
})

test_that("the transform object applies the method it was built for", {
    x <- c(-500, 0, 100, 10000)
    a <- make_transform("arcsinh", cofactor = 150)
    expect_equal(a$fn(x), asinh(x / 150))
    expect_identical(a$method, "arcsinh")

    n <- make_transform("none")
    expect_identical(n$fn(x), x)

    lg <- make_transform("logicle", logicle = list(CD3 = logicle_params_one(x)))
    expect_length(lg$fn(x, "CD3"), 4L)
    # Monotone: a transform that reordered intensities would move cells across
    # gates for no reason connected to the data.
    expect_false(is.unsorted(lg$fn(sort(x), "CD3")))
})

test_that("a transform refuses the inputs it cannot honour", {
    expect_error(make_transform("arcsinh", cofactor = 0), "positive cofactor")
    expect_error(
        make_transform("arcsinh", cofactor = NULL),
        "positive cofactor"
    )
    expect_error(make_transform("logicle"), "derive_logicle_pooled")
    # A marker without parameters stops the run and does not get a default
    # scale.
    lg <- make_transform(
        "logicle",
        logicle = list(CD3 = logicle_params_one(1:100))
    )
    expect_error(lg$fn(1:10, "CD4"), "no logicle parameters")
})

test_that("logicle keeps compensated negatives on scale", {
    # The property that motivates offering logicle at all: arcsinh with a large
    # derived cofactor compresses the negative population toward zero, while
    # logicle spreads it over its linear region.
    withr::local_seed(5)
    x <- c(stats::rnorm(4000, -300, 80), stats::rnorm(4000, 30000, 5000))
    lg <- make_transform("logicle", logicle = list(M = logicle_params_one(x)))
    neg <- x[x < 0]
    expect_gt(diff(range(lg$fn(neg, "M"))), 0.1)
})

test_that("Cramer's V is 1 when one variable determines the other", {
    b <- rep(c("run1", "run2"), each = 20)
    expect_equal(cramers_v(b, b), 1, tolerance = 1e-8)
    # Independent labels give a value near zero, with sampling noise.
    withr::local_seed(2)
    expect_lt(cramers_v(b, sample(c("A", "B"), 40, TRUE)), 0.5)
    expect_true(is.na(cramers_v(rep("only", 10), rep(c("x", "y"), 5))))
})

test_that("quantile alignment removes a batch shift and preserves order", {
    withr::local_seed(11)
    n <- 3000
    batch <- rep(c("b1", "b2"), each = n / 2)
    x <- c(stats::rnorm(n / 2, 0, 1), stats::rnorm(n / 2, 2.5, 1)) # b2 shifted
    before <- abs(diff(tapply(x, batch, stats::median)))
    after <- abs(diff(tapply(align_quantiles(x, batch), batch, stats::median)))
    expect_gt(before, 2)
    expect_lt(after, 0.15)

    # Monotone within batch: the map may not reorder cells, or it would invent
    # structure that was never measured.
    i <- which(batch == "b2")
    expect_identical(order(align_quantiles(x, batch)[i]), order(x[i]))
})

test_that("batch correction refuses when batch is confounded with group", {
    # Each batch is one group. The correction would also remove the difference
    # between the groups, so it is refused.
    withr::local_seed(4)
    tm <- matrix(
        stats::rnorm(600),
        ncol = 3,
        dimnames = list(NULL, c("CD3", "CD4", "CD8"))
    )
    batch <- rep(c("b1", "b2"), each = 100)
    group <- batch
    r <- suppressMessages(correct_batch(tm, batch, group))
    expect_false(r$corrected)
    expect_identical(r$tmat, tm)
    expect_match(r$reason, "^refused")
    expect_equal(r$cramers_v, 1, tolerance = 1e-8)

    # The refusal can be overridden, and this is recorded. With the default
    # goal, `group`, each group has only one batch and there is nothing to
    # align, which is reported. The goal `pooled` aligns.
    f <- suppressMessages(correct_batch(tm, batch, group, force = TRUE))
    expect_false(f$corrected)
    expect_match(f$reason, "no batch holds cells of every group")
    fp <- suppressMessages(correct_batch(
        tm,
        batch,
        group,
        force = TRUE,
        goal = "pooled"
    ))
    expect_true(fp$corrected)
    expect_match(fp$reason, "FORCED")
})

test_that("batch correction proceeds when batch and group are separable", {
    withr::local_seed(6)
    tm <- matrix(
        stats::rnorm(1200),
        ncol = 3,
        dimnames = list(NULL, c("CD3", "CD4", "CD8"))
    )
    batch <- rep(c("b1", "b2"), each = 200)
    group <- rep(rep(c("case", "ctrl"), each = 100), 2) # crossed with batch
    tm[batch == "b2", ] <- tm[batch == "b2", ] + 1.5
    r <- suppressMessages(correct_batch(tm, batch, group))
    expect_true(r$corrected)
    expect_lt(abs(diff(tapply(r$tmat[, "CD3"], batch, stats::median))), 0.2)
})

test_that("a single batch level is a no-op, not an error", {
    tm <- matrix(
        stats::rnorm(60),
        ncol = 3,
        dimnames = list(NULL, c("a", "b", "c"))
    )
    r <- correct_batch(tm, rep("one", 20))
    expect_false(r$corrected)
    expect_identical(r$tmat, tm)
    expect_match(r$reason, "only one batch")
})

test_that("the refusal threshold is Cohen's large association for the table", {
    expect_equal(
        cramers_v_limit(rep(c("a", "b"), 10), rep(c("x", "y"), each = 10)),
        0.5
    )
    expect_equal(
        cramers_v_limit(
            rep(c("a", "b", "c"), 10),
            rep(c("x", "y", "z"), each = 10)
        ),
        0.5 / sqrt(2)
    )
})

test_that("each group is aligned to its own distribution, so a group difference survives", {
    # Batch b1 holds mostly cases, b2 mostly controls; cases sit 2 units higher;
    # b2 also carries a 1-unit batch shift. A goal pooled over cells pulls the
    # groups together; per-group goals averaged over batches, as CytoNorm
    # averages them, keep the 2-unit difference and remove the shift.
    withr::local_seed(8)
    grp <- c(
        rep("case", 160),
        rep("ctrl", 40),
        rep("case", 40),
        rep("ctrl", 160)
    )
    bat <- rep(c("b1", "b2"), each = 200)
    x <- stats::rnorm(400, 0, 0.3) +
        ifelse(grp == "case", 2, 0) +
        ifelse(bat == "b2", 1, 0)
    tm <- cbind(CD3 = x, CD4 = x)
    gdiff <- function(m) unname(diff(tapply(m[, "CD3"], grp, stats::median)))
    g <- suppressMessages(correct_batch(tm, bat, grp, max_cramers_v = 1))
    p <- suppressMessages(correct_batch(
        tm,
        bat,
        grp,
        max_cramers_v = 1,
        goal = "pooled"
    ))
    expect_equal(abs(gdiff(g$tmat)), 2, tolerance = 0.1)
    expect_lt(abs(gdiff(p$tmat)), abs(gdiff(g$tmat)))
    # the batch shift is gone within each group
    within <- tapply(
        g$tmat[grp == "ctrl", "CD3"],
        bat[grp == "ctrl"],
        stats::median
    )
    expect_lt(abs(diff(within)), 0.15)
})

test_that("groups measured in different batches stay on one scale", {
    # Identical cells in every group, batch 2 one unit high; group A was
    # measured in batch 1 only. Aligned to their own batches, B and C moved half
    # a unit away from A.
    set.seed(3)
    mk <- function(g, b, n = 2000) {
        data.frame(x = rnorm(n, 2, 0.5) + (b == "b2"), group = g, batch = b)
    }
    d <- rbind(
        mk("A", "b1"),
        mk("A", "b1"),
        mk("B", "b1"),
        mk("B", "b2"),
        mk("C", "b1"),
        mk("C", "b2")
    )
    y <- align_within_groups(d$x, d$batch, d$group)
    med <- tapply(y, d$group, stats::median)
    expect_lt(max(med) - min(med), 0.05)
    expect_equal(common_batches(d$batch, d$group), "b1")

    # No batch holding every group: nothing is corrected, and it says why.
    d3 <- rbind(mk("A", "b1"), mk("B", "b2"))
    r <- suppressMessages(correct_batch(
        cbind(M = d3$x),
        d3$batch,
        d3$group,
        force = TRUE
    ))
    expect_false(r$corrected)
    expect_match(r$reason, "no batch holds cells of every group")
})
