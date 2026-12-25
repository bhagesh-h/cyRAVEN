# Learned convex gates on many cells.

test_that("recall does not depend on the subsample ceiling", {
    # The number of target cells was once counted before the subsample to
    # max_cells and recall after it, so recall was too low by the share that was
    # drawn: 0.5 for 40,000 cells.
    withr::local_seed(7)
    n <- 12000
    a <- stats::rnorm(n)
    b <- stats::rnorm(n)
    X <- cbind(M1 = a, M2 = b)
    y <- as.integer(a > 1.2 & b > 0.6)

    full <- learn_convex_gate(X, y, max_cells = 20000L, seed = 1) # no subsample
    half <- learn_convex_gate(X, y, max_cells = 6000L, seed = 1) # 2x subsample
    expect_false(is.null(full))
    expect_false(is.null(half))
    # The gates differ a little between subsamples. The scale of recall must
    # not.
    expect_lt(abs(full$metrics[["recall"]] - half$metrics[["recall"]]), 0.2)
    expect_gt(half$metrics[["recall"]], 0.7)
})

test_that("a large target population does not overflow the recall rescale", {
    # Recall is rescaled with the product of two integer counts. With 123,322
    # target cells it exceeded .Machine$integer.max and became NA, and the log
    # said "no gate could be fitted".
    withr::local_seed(7)
    n <- 200000
    a <- stats::rnorm(n)
    b <- stats::rnorm(n)
    y <- as.integer(a > -1.5) # about 187,000 targets
    expect_gt(sum(y) * (20000 * mean(y)), .Machine$integer.max)
    g <- withCallingHandlers(
        learn_convex_gate(cbind(M1 = a, M2 = b), y, seed = 1),
        warning = function(w) stop("warning: ", conditionMessage(w))
    )
    expect_false(is.null(g))
    expect_gt(g$metrics[["recall"]], 0.8)
})

test_that("a population living in the far tail is still recovered", {
    # The realistic shape of an undescribed cluster: a corner of the marker
    # space, largely made of cells beyond the percentiles used to set the
    # working scale.
    withr::local_seed(7)
    n <- 20000
    a <- stats::rnorm(n)
    b <- stats::rnorm(n)
    y <- as.integer(a > 1.8 & b > 0.9)
    g <- learn_convex_gate(cbind(M1 = a, M2 = b), y, seed = 1)
    expect_false(is.null(g))
    expect_gt(g$metrics[["recall"]], 0.7)
    expect_gt(g$metrics[["f1"]], 0.75)
})
