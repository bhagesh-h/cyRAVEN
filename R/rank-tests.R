# Exact rank tests, with ties
#
# The normal approximation of wilcox.test() is poor for small groups. For two
# completely separated groups of three it gives p = 0.081, while the smallest
# possible p-value is 0.100.
#
# R's exact distribution assumes no ties and falls back to the approximation
# when there are some. Population frequencies are often tied, for example
# several samples at 0%.
#
# Computed here is the exact conditional distribution of the rank statistic
# given the observed midranks: every assignment of the pooled midranks to the
# two groups (or every pattern of signs in the paired test) is equally likely
# under the null hypothesis. This is the exact test of coin's wilcox_test() and
# wilcoxsign_test() (Hothorn et al. 2008; the shift algorithm of Streitberg and
# Roehmel 1986), done by dynamic programming over doubled midranks. Without ties
# it equals R's exact test. Two-sided p-values are twice the smaller tail, as in
# wilcox.test(). Above `max_n` observations the normal approximation is used.

#' Exact two-sample Wilcoxon rank-sum p-value, ties included
#'
#' @param a,b numeric vectors; non-finite values are dropped.
#' @param max_n above this many observations in total, the normal
#'   approximation with continuity correction is used instead. Default `60L`.
#' @return two-sided p-value, or NA when either group is empty.
#' @keywords internal
rank_sum_p <- function(a, b, max_n = 60L) {
    a <- a[is.finite(a)]
    b <- b[is.finite(b)]
    n1 <- length(a)
    n <- n1 + length(b)
    if (!n1 || n1 == n) {
        return(NA_real_)
    }
    if (n > max_n) {
        return(suppressWarnings(
            stats::wilcox.test(a, b, exact = FALSE)$p.value
        ))
    }
    s <- as.integer(round(2 * rank(c(a, b))))
    tot <- sum(s)
    # dp[k + 1, w + 1]: the number of k-element subsets whose scores sum to w
    dp <- matrix(0, n1 + 1L, tot + 1L)
    dp[1L, 1L] <- 1
    for (i in seq_len(n)) {
        si <- s[i]
        for (k in min(i, n1):1L) {
            dp[k + 1L, (si + 1L):(tot + 1L)] <- dp[
                k + 1L,
                (si + 1L):(tot + 1L)
            ] +
                dp[k, seq_len(tot + 1L - si)]
        }
    }
    two_sided_p(dp[n1 + 1L, ], sum(s[seq_len(n1)]))
}

#' Exact Wilcoxon signed-rank p-value for paired differences, ties included
#'
#' Zero differences are dropped, as [stats::wilcox.test()] drops them.
#'
#' @param d numeric vector of paired differences.
#' @param max_n above this many non-zero differences, the normal approximation
#'   with continuity correction is used instead. Default `60L`.
#' @return two-sided p-value, or NA when no difference is non-zero.
#' @keywords internal
signed_rank_p <- function(d, max_n = 60L) {
    d <- d[is.finite(d) & d != 0]
    n <- length(d)
    if (!n) {
        return(NA_real_)
    }
    if (n > max_n) {
        return(suppressWarnings(stats::wilcox.test(d, exact = FALSE)$p.value))
    }
    s <- as.integer(round(2 * rank(abs(d))))
    tot <- sum(s)
    # each score enters the positive sum or does not, with equal probability
    dist <- c(1, numeric(tot))
    for (si in s) {
        dist <- dist + c(numeric(si), dist[seq_len(tot + 1L - si)])
    }
    two_sided_p(dist, sum(s[d > 0]))
}

#' Two-sided p-value from a counted null distribution
#' @param counts counts of the statistic at 0, 1, ..., length - 1.
#' @param obs observed statistic.
#' @return twice the smaller tail probability, at most 1.
#' @keywords internal
two_sided_p <- function(counts, obs) {
    w <- seq_along(counts) - 1L
    pr <- counts / sum(counts)
    min(1, 2 * min(sum(pr[w <= obs]), sum(pr[w >= obs])))
}

#' Spearman correlation test, exact where the sample is small
#'
#' `cor.test(method = "spearman", exact = FALSE)` uses the t approximation,
#' which at the cohort sizes this package is written for is poor in the
#' direction that matters: perfect rank agreement at n = 5 has exact p =
#' 2/120 = 0.017, and the approximation gives about 4e-24. This follows the
#' rule of [rank_sum_p()]:
#'
#' * no ties: R's own exact algorithm (`exact = TRUE`, AS 89: the exact null
#'   distribution up to n = 9, an Edgeworth series above);
#' * ties and n <= 8: the exact permutation distribution, every one of the n!
#'   assignments of the observed midranks;
#' * ties and 8 < n <= `max_n`: a permutation test with `B` random assignments
#'   from a fixed local seed (the global RNG stream is left untouched), p =
#'   (hits + 1) / (B + 1);
#' * n > `max_n`: the t approximation, which is good there.
#'
#' @param x,y numeric vectors of equal length, finite values only.
#' @param max_n largest n given a small-sample treatment. Default 60L.
#' @param B permutations for the tied case. Default 20000L.
#' @param seed seed for the local RNG stream. Default 42L.
#' @return list(estimate = Spearman's rho, p.value = two-sided p).
#' @keywords internal
spearman_p <- function(x, y, max_n = 60L, B = 20000L, seed = 42L) {
    n <- length(x)
    rx <- rank(x)
    ry <- rank(y)
    rho <- suppressWarnings(stats::cor(rx, ry))
    if (!is.finite(rho)) {
        return(list(estimate = NA_real_, p.value = NA_real_))
    }
    ties <- anyDuplicated(x) > 0L || anyDuplicated(y) > 0L
    if (n > max_n) {
        return(list(
            estimate = rho,
            p.value = suppressWarnings(
                stats::cor.test(
                    x,
                    y,
                    method = "spearman",
                    exact = FALSE
                )$p.value
            )
        ))
    }
    if (!ties) {
        return(list(
            estimate = rho,
            p.value = suppressWarnings(
                stats::cor.test(x, y, method = "spearman", exact = TRUE)$p.value
            )
        ))
    }
    obs <- abs(rho) - 1e-12
    if (n <= 8L) {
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
        r <- vapply(perms(ry), function(p) stats::cor(rx, p), numeric(1))
        return(list(estimate = rho, p.value = mean(abs(r) >= obs)))
    }
    r <- withr::with_seed(seed, {
        vapply(
            seq_len(B),
            function(i) stats::cor(rx, ry[sample.int(n)]),
            numeric(1)
        )
    })
    list(estimate = rho, p.value = (sum(abs(r) >= obs) + 1) / (B + 1))
}

#' Kruskal-Wallis p-value, by permutation where the chi-square is poor
#'
#' `kruskal.test()` compares H with a chi-square distribution. This is adequate
#' from about five observations per group (Kruskal and Wallis 1952) and
#' conservative below: in simulations without a difference it rejected 1.2% (3 x
#' 3) and 3.9% (4 x 3) at a nominal 5%.
#'
#' Where a group has fewer than `min_group` values and the total is at most
#' `max_n`, the p-value comes from `B` random permutations of the observed
#' midranks, p = (hits + 1) / (B + 1). The seed is fixed and local, and the
#' random stream of the session is not changed. The statistic is the
#' between-group sum of squared rank sums, which orders permutations in the same
#' way as H.
#'
#' @param x numeric values.
#' @param g group labels, same length.
#' @param min_group smallest group size at which the chi-square is used.
#'   Default 5L.
#' @param max_n largest total given the permutation treatment. Default 60L.
#' @param B permutations. Default 20000L.
#' @param seed seed for the local RNG stream. Default 42L.
#' @return list(statistic = H with the tie correction, p.value, method).
#' @keywords internal
kruskal_p <- function(
    x,
    g,
    min_group = 5L,
    max_n = 60L,
    B = 20000L,
    seed = 42L
) {
    ok <- is.finite(x) & !is.na(g)
    x <- x[ok]
    g <- as.character(g[ok])
    ng <- table(g)
    if (length(ng) < 2L) {
        return(list(
            statistic = NA_real_,
            p.value = NA_real_,
            method = NA_character_
        ))
    }
    kt <- tryCatch(stats::kruskal.test(x, factor(g)), error = function(e) NULL)
    H <- if (is.null(kt)) NA_real_ else unname(kt$statistic)
    if (min(ng) >= min_group || length(x) > max_n) {
        return(list(
            statistic = H,
            p.value = if (is.null(kt)) NA_real_ else kt$p.value,
            method = "Kruskal-Wallis (chi-square)"
        ))
    }
    r <- rank(x)
    if (stats::var(r) == 0) {
        return(list(
            statistic = H,
            p.value = 1,
            method = "Kruskal-Wallis (permutation)"
        ))
    }
    lev <- names(ng)
    n <- length(r)
    stat <- function(rs) {
        sum(vapply(lev, function(l) sum(rs[g == l])^2 / ng[[l]], numeric(1)))
    }
    obs <- stat(r)
    # positions of each group, for the permuted rank matrix
    pos <- lapply(lev, function(l) which(g == l))
    sims <- withr::with_seed(seed, {
        R <- vapply(seq_len(B), function(i) r[sample.int(n)], numeric(n))
        Reduce(
            `+`,
            lapply(seq_along(lev), function(j) {
                colSums(R[pos[[j]], , drop = FALSE])^2 / length(pos[[j]])
            })
        )
    })
    list(
        statistic = H,
        p.value = (sum(sims >= obs - 1e-9 * abs(obs)) + 1) / (B + 1),
        method = "Kruskal-Wallis (permutation)"
    )
}

#' Percentile bootstrap interval for Cliff's delta, stratified by group
#'
#' Each arm is resampled within itself, so every resample keeps both groups and
#' their sizes, as the clinical associations do. Below `min_arm` values in
#' either arm no interval is claimed: an arm of two has three distinct
#' resamples. The draws come from a fixed local seed and leave the global RNG
#' stream untouched.
#'
#' @param a,b the two groups' values (reference, comparison).
#' @param B resamples. Default 2000L.
#' @param min_arm fewest values per arm for an interval. Default 4L.
#' @param seed seed for the local RNG stream. Default 42L.
#' @return c(low, high), the 2.5th and 97.5th percentiles, or NAs.
#' @keywords internal
cliff_delta_ci <- function(a, b, B = 2000L, min_arm = 4L, seed = 42L) {
    a <- a[is.finite(a)]
    b <- b[is.finite(b)]
    if (min(length(a), length(b)) < min_arm) {
        return(c(NA_real_, NA_real_))
    }
    na <- length(a)
    nb <- length(b)
    v <- withr::with_seed(seed, {
        vapply(
            seq_len(as.integer(B)),
            function(i) {
                aa <- a[sample.int(na, na, replace = TRUE)]
                bb <- b[sample.int(nb, nb, replace = TRUE)]
                mean(outer(bb, aa, ">")) - mean(outer(bb, aa, "<"))
            },
            numeric(1)
        )
    })
    unname(stats::quantile(v, c(0.025, 0.975)))
}
