# The rare draw over many repeats.

rare_cohort <- function(n_common = 9500L, n_rare = 500L, seed = 9) {
    had <- exists(".Random.seed", .GlobalEnv)
    old <- if (had) get(".Random.seed", .GlobalEnv) else NULL
    on.exit(
        {
            if (had) {
                assign(".Random.seed", old, .GlobalEnv)
            } else if (exists(".Random.seed", .GlobalEnv)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        },
        add = TRUE
    )
    set.seed(seed)
    X <- rbind(
        cbind(
            A = stats::rnorm(n_common, 0, 1),
            B = stats::rnorm(n_common, 0, 1)
        ),
        cbind(
            A = stats::rnorm(n_rare, 8, 0.4),
            B = stats::rnorm(n_rare, 8, 0.4)
        )
    )
    list(X = X, is_rare = rep(c(FALSE, TRUE), c(n_common, n_rare)))
}

test_that("the rare draw takes exactly n cells with known inclusion probabilities", {
    # A3. Randomised systematic PPS: fixed size, and each cell's inclusion
    # frequency over repeated draws matches its stated probability.
    d <- rare_cohort(n_common = 1900L, n_rare = 100L)
    idx <- seq_len(nrow(d$X))
    w <- density_weights(d$X, k = 20L, seed = 1L)
    p <- w + stats::quantile(w[w > 0], 0.05, names = FALSE)
    pi <- pps_inclusion(p, 300L)
    expect_equal(sum(pi), 300, tolerance = 1e-8)
    hits <- numeric(length(idx))
    for (s in 1:400) {
        r <- draw_subsample_rare(idx, d$X, 300L, seed = s)
        expect_length(r$idx, 300L)
        hits[r$idx] <- hits[r$idx] + 1
    }
    freq <- hits / 400
    # grouped by stated probability, the observed frequency tracks it
    bins <- cut(pi, c(0, 0.05, 0.1, 0.2, 0.5, 1), include.lowest = TRUE)
    obs <- tapply(freq, bins, mean)
    exp <- tapply(pi, bins, mean)
    ok <- !is.na(obs)
    expect_true(all(abs(obs[ok] - exp[ok]) < 0.03))
})
