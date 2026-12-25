# =============================================================================
# Figure-side statistics
# =============================================================================

test_that("subcluster shifts spend no draws from the RNG stream", {
    # Cliff's delta is calculated from all cells.
    set.seed(9)
    n <- 6000L
    cells <- data.frame(
        cohort = rep(c("ref", "case"), each = n),
        population_label = "T cells",
        CD4 = c(stats::rnorm(n), stats::rnorm(n, 0.5))
    )
    sub <- rep(1:2, length.out = 2L * n)
    before <- .Random.seed
    sh <- stats_subcluster_shifts(
        cells,
        markers = "CD4",
        subcluster = sub,
        group_col = "cohort",
        reference = "ref"
    )
    expect_identical(.Random.seed, before)
    expect_false(is.null(sh))
    expect_true(all(is.finite(sh[[grep("cliff", names(sh))[1]]])))
})

test_that("figure pages drawn on several cores are the pages drawn on one", {
    # S4.
    skip_on_os("windows")
    f <- function(i) i^2
    withr::local_options(cyraven.figure_cores = 1L)
    a <- figure_lapply(1:6, f)
    withr::local_options(cyraven.figure_cores = 2L) # R CMD check allows 2
    b <- figure_lapply(1:6, f)
    expect_identical(a, b)
})
