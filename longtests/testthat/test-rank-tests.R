# The exact p value that tests/testthat/test-rank-tests.R compares with.

test_that("the exact Kruskal-Wallis p of three separated groups of three", {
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
    expect_equal(exact, 1296 / 362880)
    expect_lt(abs(kruskal_p(1:9, g)$p.value - exact), 0.002)
})
