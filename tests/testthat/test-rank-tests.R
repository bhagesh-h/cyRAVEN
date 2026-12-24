# Exact rank tests: identical to R's exact test without ties, exact (as coin
# computes it) with them, and never the small-sample normal approximation.

test_that("without ties the rank-sum p equals R's exact test", {
    for (nn in list(c(3, 3), c(3, 4), c(4, 4), c(2, 8), c(5, 5), c(6, 9))) {
        set.seed(sum(nn))
        a <- rnorm(nn[1])
        b <- rnorm(nn[2], 1)
        expect_equal(
            rank_sum_p(a, b),
            stats::wilcox.test(a, b)$p.value,
            tolerance = 1e-10
        )
    }
    # the case the approximation got wrong: 0.081 instead of 0.100
    expect_equal(rank_sum_p(1:3, 4:6), 0.1)
})

test_that("with ties the rank-sum p is the exact permutation p", {
    a <- c(0, 0, 1.2, 3)
    b <- c(0, 2, 4, 5, 5)
    # brute force over every split of the pooled midranks
    r <- rank(c(a, b))
    obs <- sum(r[1:4])
    sums <- combn(9, 4, function(i) sum(r[i]))
    p_bf <- min(1, 2 * min(mean(sums <= obs + 1e-9), mean(sums >= obs - 1e-9)))
    expect_equal(rank_sum_p(a, b), p_bf, tolerance = 1e-12)
})

test_that("the signed-rank p is exact, matches R without ties, and drops zeros", {
    d <- c(1.5, 2.1, -0.4, 3.3, 2.8, 0.9)
    expect_equal(
        signed_rank_p(d),
        stats::wilcox.test(d)$p.value,
        tolerance = 1e-10
    )
    dz <- c(d, 0, 0)
    expect_equal(signed_rank_p(dz), signed_rank_p(d))
    # ties in |d|: brute force over every sign pattern
    dt <- c(1, 1, -2, 2, 3, 3, 3)
    r <- rank(abs(dt))
    obs <- sum(r[dt > 0])
    sgn <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(dt))))
    v <- apply(sgn, 1, function(z) sum(r[z]))
    p_bf <- min(1, 2 * min(mean(v <= obs + 1e-9), mean(v >= obs - 1e-9)))
    expect_equal(signed_rank_p(dt), p_bf, tolerance = 1e-12)
})

test_that("large samples use the normal approximation", {
    set.seed(1)
    a <- rnorm(40)
    b <- rnorm(40, 0.5)
    expect_equal(
        rank_sum_p(a, b),
        stats::wilcox.test(a, b, exact = FALSE)$p.value
    )
})

test_that("Spearman p is exact at small n, not the t approximation", {
    # Perfect agreement of ranks with n = 5: 2 of 120 orders are as extreme, so
    # p = 0.0167. The t approximation gives about 4e-24.
    expect_equal(spearman_p(1:5, 1:5)$p.value, 2 / 120, tolerance = 1e-9)
    # With ties at n <= 8 every assignment of the midranks is enumerated.
    x <- c(1, 2, 2, 3, 4, 5)
    y <- c(1, 3, 2, 2, 5, 4)
    ry <- rank(y)
    rx <- rank(x)
    all_p <- as.matrix(expand.grid(rep(list(1:6), 6)))
    all_p <- all_p[apply(all_p, 1, function(r) length(unique(r)) == 6), ]
    r <- apply(all_p, 1, function(i) cor(rx, ry[i]))
    expect_equal(
        spearman_p(x, y)$p.value,
        mean(abs(r) >= abs(cor(rx, ry)) - 1e-12)
    )
    # The tied, larger case is a permutation test that leaves the RNG alone.
    set.seed(1)
    before <- .Random.seed
    z <- spearman_p(c(1:10, 10), c(2, 1, 3:11))
    expect_identical(.Random.seed, before)
    expect_true(z$p.value > 0 && z$p.value < 0.01)
})

test_that("Kruskal-Wallis uses permutation when a group is small", {
    # B6. Three completely separated groups of three: the exact p is
    # 3! (3!)^3 / 9! = 1296 / 362880 = 0.0036, by enumeration below; the
    # chi-square approximation gives 0.027. At these sizes it is conservative.
    x <- c(1, 2, 3, 4, 5, 6, 7, 8, 9)
    g <- rep(c("a", "b", "c"), each = 3)
    perms <- function(v) {
        if (length(v) <= 1L) {
            list(v)
        } else {
            unlist(
                lapply(seq_along(v), function(i) {
                    lapply(perms(v[-i]), function(p) c(v[i], p))
                }),
                recursive = FALSE
            )
        }
    }
    st <- function(r) sum(tapply(r, g, sum)^2 / 3)
    all_s <- vapply(perms(1:9), st, numeric(1))
    exact <- mean(all_s >= st(1:9) - 1e-9)
    kp <- kruskal_p(x, g)
    expect_identical(kp$method, "Kruskal-Wallis (permutation)")
    expect_lt(abs(kp$p.value - exact), 0.002)
    expect_lt(kp$p.value, stats::kruskal.test(x, factor(g))$p.value)
    # five or more per group: the chi-square, unchanged
    set.seed(2)
    y <- stats::rnorm(15)
    h <- rep(c("a", "b", "c"), each = 5)
    expect_equal(
        kruskal_p(y, h)$p.value,
        stats::kruskal.test(y, factor(h))$p.value
    )
    expect_equal(
        kruskal_p(y, h)$statistic,
        unname(stats::kruskal.test(y, factor(h))$statistic)
    )
})
