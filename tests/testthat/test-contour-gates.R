# G1 (b): a mixture-model contour on two markers.

# Two monocyte-like clusters that overlap on both markers, with no density
# valley on either axis or between them: classical (CD14 high, CD16 low) and a
# smaller CD16-brighter cluster next to it.
two_clusters <- function(n = 4000, seed = 3) {
    withr::with_seed(seed, {
        a <- cbind(stats::rnorm(n, 4, 0.4), stats::rnorm(n, 0.8, 0.4))
        b <- cbind(stats::rnorm(n / 4, 3.4, 0.4), stats::rnorm(n / 4, 1.9, 0.4))
        list(
            x = c(a[, 1], b[, 1]),
            y = c(a[, 2], b[, 2]),
            truth = rep(c(TRUE, FALSE), c(n, n / 4))
        )
    })
}

test_that("a contour: key becomes a condition on a derived channel", {
    spec <- resolve_population_parents(list(
        Monocytes = list(CD3 = "below", CD14 = "above"),
        `Classical monocytes` = list(
            parent = "Monocytes",
            contour = list(
                markers = c("CD14", "CD16"),
                toward = c("high", "low")
            )
        )
    ))
    k <- "contour(CD14 high, CD16 low) in Monocytes"
    expect_identical(spec[["Classical monocytes"]][[k]], "below")
    st <- attr(spec, "contours")[[k]]
    expect_identical(st$markers, c("CD14", "CD16"))
    expect_identical(st$level, 0.9)
    expect_identical(st$k, 1:4)
    expect_identical(
        attr(spec, "cut_scope")[["Classical monocytes"]][[k]],
        "Monocytes"
    )
    expect_setequal(
        expand_pair_markers(names(spec[["Classical monocytes"]]), spec),
        c("CD3", "CD14", "CD16")
    )
    expect_true(is_derived_key(k))
    expect_false(is_pair_key(k))
    one <- resolve_population_parents(list(
        A = list(
            contour = list(
                markers = c("CD14", "CD16"),
                toward = c("high", "low"),
                level = 0.8,
                k = 2
            )
        )
    ))
    expect_identical(
        attr(one, "contours")[["contour(CD14 high, CD16 low)"]]$k,
        2L
    )
    expect_identical(
        attr(one, "contours")[["contour(CD14 high, CD16 low)"]]$level,
        0.8
    )
    expect_error(
        resolve_population_parents(list(
            A = list(contour = list(markers = "CD14"))
        )),
        "needs markers"
    )
    expect_error(
        resolve_population_parents(list(
            A = list(
                contour = list(
                    markers = c("CD14", "CD16"),
                    toward = c("high", "low"),
                    level = 1.2
                )
            )
        )),
        "level"
    )
    expect_error(
        resolve_population_parents(list(
            A = list(
                any_of = list(
                    contour = list(
                        markers = c("CD14", "CD16"),
                        toward = c("high", "low")
                    )
                )
            )
        )),
        "any_of"
    )
    expect_error(
        resolve_population_parents(list(
            A = list(
                contour = list(
                    markers = c("CD14", "CD16"),
                    toward = c("high", "low")
                )
            ),
            B = list(
                contour = list(
                    markers = c("CD14", "CD16"),
                    toward = c("high", "low"),
                    k = 2
                )
            )
        )),
        "declared twice"
    )
})

test_that("the mixture finds the declared cluster where no valley separates them", {
    skip_if_not_installed("flowClust")
    d <- two_clusters()
    expect_false(is.finite(density_valley(d$x)))
    set <- list(toward = c("high", "low"), level = 0.9, k = 1:4)
    f <- contour_fit(d$x, d$y, set = set)
    expect_true(f$ok)
    expect_lt(sqrt(sum((f$mu - c(4, 0.8))^2)), 0.25)
    lv <- contour_levels(f, d$x, d$y)
    inside <- lv < 0.9
    # most of the declared cluster is inside and most of the other is not
    expect_gt(mean(inside[d$truth]), 0.75)
    expect_lt(mean(inside[!d$truth]), 0.25)
    # the contour is d2 = 2 qf(level, 2, nu): levels and distances agree
    d2 <- stats::mahalanobis(cbind(d$x, d$y), f$mu, f$sigma)
    expect_identical(inside, d2 < f$d2_cut)
    expect_equal(f$d2_cut, 2 * stats::qf(0.9, 2, f$nu))
    expect_gt(f$nu, 4) # Gaussian clusters: lighter tails than t4
    # the other side picks the other cluster
    g <- contour_fit(
        d$x,
        d$y,
        set = list(toward = c("low", "high"), level = 0.9, k = 1:4)
    )
    expect_gt(g$mu[2], f$mu[2] + 0.5)
})

test_that("with nu estimated, BIC finds the true number of clusters", {
    # With nu fixed at 4, BIC over t components chose 4 clusters for these 2 and
    # 5 for the 3 (Gaussian tails are lighter than t4's): see R/contour-gates.R.
    skip_if_not_installed("flowClust")
    set <- list(toward = c("high", "low"), level = 0.9, k = 1:5)
    d <- two_clusters()
    expect_identical(contour_fit(d$x, d$y, set = set)$K, 2L)
    x3 <- withr::with_seed(1, c(d$x, stats::rnorm(800, 1.5, 0.5)))
    y3 <- withr::with_seed(2, c(d$y, stats::rnorm(800, 2.8, 0.4)))
    expect_identical(contour_fit(x3, y3, set = set)$K, 3L)
})

test_that("a fit leaves the caller's random stream where it was", {
    skip_if_not_installed("flowClust")
    d <- two_clusters(1000)
    set.seed(17)
    a <- stats::runif(3)
    set.seed(17)
    f <- contour_fit(
        d$x,
        d$y,
        set = list(toward = c("high", "low"), level = 0.9, k = 1:3)
    )
    expect_identical(stats::runif(3), a)
})

test_that("a fixed k is honoured and too few cells give no fit", {
    skip_if_not_installed("flowClust")
    d <- two_clusters(1000)
    f <- contour_fit(
        d$x,
        d$y,
        set = list(toward = c("high", "low"), level = 0.9, k = 2L)
    )
    expect_identical(f$K, 2L)
    expect_false(f$k_at_max)
    h <- contour_fit(
        d$x[1:50],
        d$y[1:50],
        set = list(toward = c("high", "low"))
    )
    expect_false(h$ok)
    expect_match(h$reason, "fewer than")
    expect_identical(contour_levels(h, d$x, d$y), rep(1, length(d$x)))
})

test_that("within a parent the contour's cut is its level and scores inside the parent", {
    skip_if_not_installed("flowClust")
    d <- two_clusters(3000)
    n <- length(d$x)
    tm <- cbind(
        CD3 = c(rep(0, n), rep(3, 1000)),
        CD14 = c(d$x, rep(0, 1000)),
        CD16 = c(d$y, rep(0, 1000))
    )
    spec <- resolve_population_parents(list(
        Monocytes = list(CD3 = "below", CD14 = "above"),
        `Classical monocytes` = list(
            parent = "Monocytes",
            contour = list(
                markers = c("CD14", "CD16"),
                toward = c("high", "low")
            )
        )
    ))
    k <- "contour(CD14 high, CD16 low) in Monocytes"
    tm <- cbind(tm, NA_real_)
    colnames(tm)[ncol(tm)] <- k
    thr <- c(CD3 = 1.5, CD14 = 2)
    par <- rep(TRUE, nrow(tm))
    sc <- derive_scoped_cuts(tm, thr, par, spec)
    expect_identical(sc$Monocytes$thr[[k]], 0.9)
    expect_identical(sc$Monocytes$details[[k]]$source, "mixture_contour")
    tm[, k] <- attr(sc, "contour_columns")[[k]]$values
    s <- score_populations(tm, thr, par, spec, scoped = sc, quiet = TRUE)
    cl <- s$masks[["Classical monocytes"]]
    expect_true(all(!cl | s$masks[["Monocytes"]]))
    expect_gt(sum(cl[seq_len(n)][d$truth]), 0.75 * sum(d$truth))
})

test_that("the bootstrap refits on different resamples and gives a spread", {
    skip_if_not_installed("flowClust")
    d <- two_clusters(1500)
    set <- list(toward = c("high", "low"), level = 0.9, k = 1:3)
    f <- contour_fit(d$x, d$y, set = set)
    score <- function(lv) c(inside = 100 * mean(lv < 0.9))
    u <- contour_uncertainty(
        d$x,
        d$y,
        rep(TRUE, length(d$x)),
        set,
        score = score,
        K_full = f$K,
        B = 12L,
        seed = 4L
    )
    expect_true(is.finite(u$u[["inside"]]))
    expect_gt(u$u[["inside"]], 0) # identical resamples would give 0
    expect_lt(u$u[["inside"]], 10)
    expect_identical(u$fit_rate, 1)
    expect_identical(
        contour_uncertainty(
            d$x[1:100],
            d$y[1:100],
            rep(TRUE, 100),
            set,
            score = score
        )$basis,
        "fewer than 500 parent events"
    )
})

test_that("the frequency budget carries a contour's fit term and not its level", {
    tm <- cbind(
        A = c(rep(2, 60), rep(0, 40)),
        `contour(A high, B low)` = rep(0.5, 100)
    )
    spec <- resolve_population_parents(list(
        P = list(
            A = "above",
            contour = list(markers = c("A", "B"), toward = c("high", "low"))
        )
    ))
    thr <- c(A = 1, `contour(A high, B low)` = 0.9)
    fu <- population_frequency_uncertainty(
        tm,
        thr,
        rep(TRUE, 100),
        spec,
        u = c(A = 0.1, `contour(A high, B low)` = 0),
        contour_terms = list(list(
            name = "fit of contour(A high, B low)",
            key = "contour(A high, B low)",
            u = c(P = 1.5)
        ))
    )
    b <- fu$budget
    expect_identical(
        b$u_pct_points[b$term == "fit of contour(A high, B low)"],
        1.5
    )
    expect_false("contour(A high, B low)" %in% b$term)
    expect_identical(fu$per_population$n_terms_missing, 0L)
})
