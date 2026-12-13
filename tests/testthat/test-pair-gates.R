# G1: a cut on a diagonal of two markers.

test_that("both sides of one line share one channel", {
  a <- pair_key(c("CD16", "CD14"), c("low", "high"))
  expect_identical(a$key, "pair(CD14,-CD16)")
  expect_identical(a$direction, "above")
  b <- pair_key(c("CD14", "CD16"), c("low", "high"))
  expect_identical(b$key, a$key)
  expect_identical(b$direction, "below")
  s <- pair_key(c("CD14", "CD16"), c("high", "high"))
  expect_identical(s$key, "pair(CD14,CD16)")
  expect_error(pair_key(c("CD14", "CD14"), c("high", "low")), "two different markers")
  expect_error(pair_key(c("CD14", "CD16"), c("up", "low")), "high or low")
})

test_that("a pair: key becomes a condition on a derived channel", {
  spec <- resolve_population_parents(list(
    Monocytes = list(CD3 = "below", CD14 = "above"),
    `Classical monocytes` = list(parent = "Monocytes",
                                 pair = list(markers = c("CD14", "CD16"), toward = c("high", "low"))),
    `Intermediate monocytes` = list(parent = "Monocytes",
                                    pair = list(markers = c("CD14", "CD16"), toward = c("low", "high")))))
  k <- "pair(CD14,-CD16) in Monocytes"           # cut within the parent: own channel
  expect_identical(spec[["Classical monocytes"]][[k]], "above")
  expect_identical(spec[["Intermediate monocytes"]][[k]], "below")
  expect_identical(attr(spec, "pairs")[[k]]$markers, c("CD14", "CD16"))
  expect_identical(attr(spec, "cut_scope")[["Classical monocytes"]][[k]], "Monocytes")
  expect_setequal(expand_pair_markers(names(spec[["Classical monocytes"]]), spec),
                  c("CD3", "CD14", "CD16"))
  expect_error(resolve_population_parents(list(A = list(pair = list(markers = "CD14")))),
               "needs markers")
})

test_that("the angle search finds a diagonal valley no single marker shows", {
  withr::local_seed(11)
  # Two clouds separated along x - y; each marker alone is unimodal-ish
  n <- 3000
  t <- c(stats::rnorm(n, -1.2, 0.35), stats::rnorm(n, 1.2, 0.35))   # across the line
  u <- stats::rnorm(2 * n, 0, 2.5)                                   # along it
  x <- (t + u) / sqrt(2); y <- (u - t) / sqrt(2)
  expect_false(is.finite(density_valley(x)))
  expect_false(is.finite(density_valley(y)))
  pp <- pair_projection(x, y, sign = c(1, -1))
  expect_true(is.finite(pp$rel_depth))
  expect_lt(abs(pp$angle_deg - (-45)), 10.1)
  cut <- density_valley(pp$values[seq_along(x)])
  expect_true(is.finite(cut))
  side <- pp$values > cut
  truth <- rep(c(FALSE, TRUE), each = n)
  expect_gt(mean(side == truth), 0.97)
  ln <- pair_line(pp, cut)
  expect_equal(unname(ln["a"] * x + ln["b"] * y > ln["c"]), unname(side))
})

test_that("with no valley at any angle the declared direction is kept", {
  withr::local_seed(2)
  x <- stats::rnorm(4000); y <- stats::rnorm(4000)
  pp <- pair_projection(x, y, sign = c(1, -1))
  expect_identical(pp$angle_deg, -45)
  expect_true(is.na(pp$rel_depth))
  expect_identical(pp$n_angles_with_valley, 0L)
})

test_that("a pair cut within a parent is chosen on the parent's cells and scored", {
  withr::local_seed(5)
  n <- 2500
  # monocytes (CD14+) split on a CD14 x CD16 diagonal; lymphocytes CD14-
  t <- c(stats::rnorm(n, -1.2, 0.3), stats::rnorm(n, 1.2, 0.3))
  u <- stats::rnorm(2 * n, 0, 1.5)
  mono <- cbind(CD3 = 0, CD14 = 4 + (t + u) / sqrt(2) * 0.4, CD16 = 2 + (u - t) / sqrt(2) * 0.4)
  lym <- cbind(CD3 = 3, CD14 = stats::rnorm(3000, 0, 0.3), CD16 = stats::rnorm(3000, 0, 0.3))
  tm <- rbind(mono, lym)
  spec <- resolve_population_parents(list(
    Monocytes = list(CD3 = "below", CD14 = "above"),
    `Classical monocytes` = list(parent = "Monocytes",
                                 pair = list(markers = c("CD14", "CD16"), toward = c("high", "low"))),
    `Intermediate monocytes` = list(parent = "Monocytes",
                                    pair = list(markers = c("CD14", "CD16"), toward = c("low", "high")))))
  k <- "pair(CD14,-CD16) in Monocytes"
  expect_identical(pair_scope(k, spec), "Monocytes")
  tm <- cbind(tm, NA_real_); colnames(tm)[ncol(tm)] <- k
  thr <- c(CD3 = 1.5, CD14 = 2, CD16 = 1)
  sc <- derive_scoped_cuts(tm, thr, rep(TRUE, nrow(tm)), spec)
  pp <- attr(sc, "pair_columns")[[k]]
  expect_true(is.finite(sc$Monocytes$thr[[k]]))
  expect_identical(sc$Monocytes$details[[k]]$source, "valley")
  tm[, k] <- pp$values
  s <- score_populations(tm, thr, rep(TRUE, nrow(tm)), spec, scoped = sc, quiet = TRUE)
  truth_classical <- c(rep(FALSE, n), rep(TRUE, n), rep(FALSE, 3000))
  expect_gt(mean(s$masks[["Classical monocytes"]] == truth_classical), 0.97)
  # the two sides of one line never share a cell
  expect_false(any(s$masks[["Classical monocytes"]] & s$masks[["Intermediate monocytes"]]))
  # its markers count as the population's own
  expect_false("CD14" %in% names(purity_markers(spec)[["Classical monocytes"]]))
  # the same two markers split in two places get two channels
  two <- resolve_population_parents(list(
    Monocytes = list(CD3 = "below", CD14 = "above"),
    A = list(parent = "Monocytes", pair = list(markers = c("CD14", "CD16"), toward = c("high", "low"))),
    B = list(pair = list(markers = c("CD14", "CD16"), toward = c("high", "low")))))
  expect_setequal(names(attr(two, "pairs")), c("pair(CD14,-CD16)", "pair(CD14,-CD16) in Monocytes"))
  expect_true(is.na(pair_scope("pair(CD14,-CD16)", two)))
  # the figure
  rows <- data.frame(sample_id = "s1", pair = k, marker_x = "CD14", marker_y = "CD16",
                     within = "Monocytes", needs_review = FALSE,
                     line_slope = unname(pair_line(pp, sc$Monocytes$thr[[k]])["slope"]),
                     line_intercept = unname(pair_line(pp, sc$Monocytes$thr[[k]])["intercept"]))
  pops <- list(s1 = list(tmat = tm, scored = s))
  gates <- list(s1 = list(masks = list(cd45_pos = rep(TRUE, nrow(tm)))))
  f <- suppressMessages(fig_pair_gates(pops, gates, rows, withr::local_tempdir()))
  expect_length(f, 1L)
  expect_figure_contract(f, "pair gates")
})

test_that("without a valley the line runs through the corner of the two markers' cuts", {
  withr::local_seed(8)
  # one classical cluster and nothing else: no valley along any direction
  x <- stats::rnorm(3000, 3.2, 0.25); y <- stats::rnorm(3000, 0.4, 0.25)
  pp <- pair_projection(x, y, sign = c(1, -1))
  expect_identical(pp$n_angles_with_valley, 0L)
  rr <- resolve_threshold("pair(CD14,-CD16)", pp$values)
  expect_true(rr$source %in% c("tailgate", "quantile_fallback"))
  fb <- pair_fallback(rr, pp, tx = 2, ty = 1.5)
  expect_identical(fb$source, "pair_corner")
  expect_true(fb$needs_review)
  expect_identical(fb$derived_source, rr$source)
  # the line passes through the corner (2, 1.5) ...
  ln <- pair_line(pp, fb$threshold)
  expect_equal(unname(ln["a"] * 2 + ln["b"] * 1.5), unname(ln["c"]))
  # ... so a CD14-bright, CD16-low cluster lies entirely on the classical side,
  # where the tail rule on the projection put most of it on the other
  expect_true(all(pp$values > fb$threshold))
  expect_lt(mean(pp$values > rr$threshold), 0.5)
  # a valley, an override, or a missing marker cut is left alone
  v <- list(threshold = 0, source = "valley", needs_review = FALSE)
  expect_identical(pair_fallback(v, pp, 2, 1.5), v)
  expect_identical(pair_fallback(rr, pp, NA_real_, 1.5), rr)
})

test_that("a separation along one marker is reported as at the limit", {
  withr::local_seed(9)
  # two groups apart on x alone: the deepest valley is at the edge of +-40
  x <- c(stats::rnorm(2000, -2, 0.4), stats::rnorm(2000, 2, 0.4))
  y <- stats::rnorm(4000)
  pp <- pair_projection(x, y, sign = c(1, -1))
  expect_identical(pp$declared_deg, -45)
  expect_true(pp$at_limit)
  expect_equal(abs(pp$angle_deg - pp$declared_deg), 40)
  # a true diagonal is not
  t <- c(stats::rnorm(2000, -1.5, 0.3), stats::rnorm(2000, 1.5, 0.3))
  u <- stats::rnorm(4000, 0, 1.5)
  dd <- pair_projection((t + u) / sqrt(2), (u - t) / sqrt(2), sign = c(1, -1))
  expect_false(dd$at_limit)
  # tailgate_lower is a tail rule too
  rr <- list(threshold = 0, source = "tailgate_lower", needs_review = TRUE)
  expect_identical(pair_fallback(rr, dd, 1, 1)$source, "pair_corner")
})
