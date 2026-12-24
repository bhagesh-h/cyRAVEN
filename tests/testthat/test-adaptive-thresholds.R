# =============================================================================
# Adaptive threshold selection
# =============================================================================

test_that("an adaptive tail-rule cut is flagged for review, as on the default path", {
    # X4. One mode and a right tail: no density minimum.
    set.seed(3)
    x <- c(stats::rnorm(9000, 0, 0.3), stats::rexp(1000, 1.2) + 0.5)
    r <- resolve_threshold("CD56", x, adaptive = TRUE, floor = -Inf)
    if (startsWith(r$source, "tailgate")) {
        expect_true(r$needs_review)
    }
    v <- resolve_threshold(
        "CD3",
        c(stats::rnorm(5000, 0, 0.3), stats::rnorm(5000, 3, 0.3)),
        adaptive = TRUE
    )
    expect_false(v$needs_review)
})
