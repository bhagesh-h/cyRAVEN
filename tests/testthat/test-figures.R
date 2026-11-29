# =============================================================================
# Figure-side statistics
# =============================================================================

test_that("subcluster shifts spend no draws from the RNG stream", {
  # A9. The Cliff's delta is computed exactly from all cells.
  set.seed(9)
  n <- 6000L
  cells <- data.frame(cohort = rep(c("ref", "case"), each = n),
                      population_label = "T cells",
                      CD4 = c(stats::rnorm(n), stats::rnorm(n, 0.5)))
  sub <- rep(1:2, length.out = 2L * n)
  before <- .Random.seed
  sh <- stats_subcluster_shifts(cells, markers = "CD4", subcluster = sub,
                                group_col = "cohort", reference = "ref")
  expect_identical(.Random.seed, before)
  expect_false(is.null(sh))
  expect_true(all(is.finite(sh[[grep("cliff", names(sh))[1]]])))
})
