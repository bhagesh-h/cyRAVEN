
test_that("positivity inside a population uses the population's own negative edge", {
  # B1. T cells: negative around 0, a dim activated tail around 1.2. Over all
  # CD45+ cells the HLA-DR cut sits between that and the bright monocytes
  # (around 2.2), which calls almost no T cell positive.
  set.seed(8)
  t_cells <- c(stats::rnorm(4000, 0, 0.25), stats::rnorm(600, 1.2, 0.2))
  res <- function(x) resolve_threshold("HLA-DR", x, adaptive = TRUE, floor = 0)
  w <- within_population_cut(t_cells, cd45_cut = 2.2, resolve = res)
  expect_identical(w$scope, "within population")
  expect_lt(w$threshold, 1.2)
  expect_gt(mean(t_cells > w$threshold), 0.08)
  expect_lt(mean(t_cells > 2.2), 0.01)
  # a defining marker and a small population keep the CD45+ cut
  expect_identical(within_population_cut(t_cells, 2.2, defining = TRUE, resolve = res)$threshold, 2.2)
  expect_match(within_population_cut(t_cells[1:100], 2.2, resolve = res)$scope, "fewer than 200")
})

test_that("the positivity cut records its rule and review flag", {
  # C2.
  set.seed(8)
  x <- c(stats::rnorm(4000, 0, 0.25), stats::rnorm(600, 1.2, 0.2))
  res <- function(z) resolve_threshold("HLA-DR", z, adaptive = TRUE, floor = 0)
  w <- within_population_cut(x, 2.2, resolve = res)
  expect_true(is.character(w$source) && nzchar(w$source))
  expect_false(w$needs_review)
  f <- within_population_cut(x[1:50], 2.2, resolve = res,
                             cd45_detail = list(source = "quantile_fallback", needs_review = TRUE))
  expect_identical(f$source, "quantile_fallback")
  expect_true(f$needs_review)
})

test_that("a quiet re-score does not repeat the unavailable-populations line", {
  # S6.
  tm <- cbind(CD3 = c(0, 5, 5))
  spec <- list(`T cells` = list(CD3 = "above"), `B cells` = list(CD19 = "above"))
  expect_silent(score_populations(tm, c(CD3 = 1), rep(TRUE, 3), spec, quiet = TRUE))
  expect_message(score_populations(tm, c(CD3 = 1), rep(TRUE, 3), spec), "UNAVAILABLE")
})
