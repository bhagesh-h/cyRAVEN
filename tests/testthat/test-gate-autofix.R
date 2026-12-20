# --auto-fix-gates: which hierarchy gates are evidence and which are artefacts.
#
# Two observations trigger a skip, and the second exists because the first was
# not enough. A gate can carry a perfectly respectable "valley" source and still
# be placed somewhere absurd: on the cohort that motivated this, one sample of
# 20 was the only one where a viability minimum was found, and it kept 140 of
# 79,000 cells. Because the embedding equalises cells per sample, that single
# gate throttled all 20 samples to 140 cells and cost 98% of the UMAP. Judging a
# gate on its provenance alone let that through.

test_that("a quantile fallback is skipped: retention is the constant, not the data", {
  r <- gate_needs_autofix("quantile_fallback", enabled = TRUE,
                          kept = 90, parent = 100)
  expect_true(r$skip)
  expect_match(r$reason, "quantile fallback")
})

test_that("a valley that keeps almost nothing is skipped whatever its source says", {
  r <- gate_needs_autofix("valley", enabled = TRUE, kept = 140, parent = 79000)
  expect_true(r$skip)
  expect_match(r$reason, "0.18%")
  expect_match(r$reason, "misplaced")
})

test_that("a valley with plausible retention is left alone", {
  # 95% live is ordinary for PBMC; 30% is a poor preparation but real.
  expect_false(gate_needs_autofix("valley", TRUE, kept = 95, parent = 100)$skip)
  expect_false(gate_needs_autofix("valley", TRUE, kept = 30, parent = 100)$skip)
})

test_that("the floor is far below any plausible value, not near it", {
  # 6% survives, 4% does not: the floor catches broken gates, it does not
  # enforce an expectation about viability.
  expect_false(gate_needs_autofix("valley", TRUE, kept = 6, parent = 100)$skip)
  expect_true(gate_needs_autofix("valley", TRUE, kept = 4, parent = 100)$skip)
})

test_that("both observations at once are reported as both", {
  r <- gate_needs_autofix("quantile_fallback", TRUE, kept = 1, parent = 100)
  expect_true(r$skip)
  expect_match(r$reason, "AND")
})

test_that("without the flag nothing is skipped, but the reason still explains", {
  r <- gate_needs_autofix("valley", enabled = FALSE, kept = 140, parent = 79000)
  expect_false(r$skip)
  expect_match(r$reason, "--auto-fix-gates would skip it")
  # A gate that is fine says nothing at all, so the log stays quiet.
  expect_true(is.na(gate_needs_autofix("valley", FALSE, kept = 95, parent = 100)$reason))
})

test_that("missing counts fall back to judging the source alone", {
  # apply_gate_hierarchy always supplies these, but the function must not
  # invent a verdict from NA if a future caller forgets.
  expect_true(gate_needs_autofix("quantile_fallback", TRUE)$skip)
  expect_false(gate_needs_autofix("valley", TRUE)$skip)
  expect_false(gate_needs_autofix("valley", TRUE, kept = 5, parent = 0)$skip)
})

test_that("a peer replacement is written to its own sample's threshold row", {
  # The rows include the declared controls, which the peer pool leaves out; an
  # index built from the pool shifted every row after a control.
  rows <- list(
    data.frame(sample_id = "CTRL", marker = "CD3", threshold = 1),
    data.frame(sample_id = "S1", marker = "CD3", threshold = 2),
    data.frame(sample_id = "S2", marker = "CD3", threshold = 3))
  ix <- thr_row_index(rows)
  expect_equal(unname(ix[paste("S2", "CD3", sep = "\r")]), 3L)
  expect_equal(rows[[ix[[paste("S1", "CD3", sep = "\r")]]]]$sample_id, "S1")
})

test_that("the live share of CD45+ singlets scales a WBC-based concentration", {
  # B4. 1,000 CD45+ singlets of which 800 passed the live gate: 0.8. No live
  # gate: 1.
  n <- 1200L
  cd45 <- c(rep(5, 1000), rep(0, 200))
  live <- c(rep(TRUE, 800), rep(FALSE, 200), rep(TRUE, 200))
  g <- list(masks = list(single_cells = rep(TRUE, n), cd45_pos = live & cd45 > 1),
            cd45_x = cd45, cd45_threshold = 1, viability_threshold = 2)
  expect_equal(live_share_of_cd45(g), 0.8)
  g$viability_threshold <- NA_real_
  expect_identical(live_share_of_cd45(g), 1)
})

test_that("a live-cell viability dye can be gated with the dead cells on the dim side", {
  # B5. Living cells bright (calcein-like), 15% dead and dim: with
  # dead_side = "lower" the live gate keeps the bright ones.
  withr::local_seed(3)
  n <- 30000L
  fsc <- 10^stats::rnorm(n, 5, 0.1)
  dead <- stats::runif(n) < 0.15
  dye <- ifelse(dead, stats::rnorm(n, 0, 150), stats::rnorm(n, 8000, 1200))
  ex <- cbind(`FSC-A` = fsc, `FSC-H` = fsc * 0.9 * stats::rnorm(n, 1, 0.02),
              `SSC-A` = 10^stats::rnorm(n, 4.5, 0.2), Calcein = dye,
              CD45 = stats::rnorm(n, 4000, 400))
  rd <- list(exprs = ex, scatter_cols = c(`FSC-A` = 1L, `FSC-H` = 2L, `SSC-A` = 3L),
             marker_cols = c(Calcein = 4L, CD45 = 5L), sample_id = "s")
  g <- suppressMessages(apply_gate_hierarchy(rd, cofactor = 150, viability_name = "Calcein",
                                             dead_side = "lower"))
  kept <- g$masks$live_cells
  expect_gt(mean(!dead[kept]), 0.97)
  expect_gt(mean(kept[!dead & g$masks$single_cells]), 0.9)
  expect_identical(g$viability_sign, -1)
  expect_message(viability_dead_side(NULL, "Calcein"), "not a known dead-cell dye")
  expect_identical(suppressMessages(viability_dead_side(NULL, "Zombie NIR")), "upper")
  expect_error(viability_dead_side("sideways"), "upper' or 'lower")
})

test_that("a lineage stain with no positive cells and a borrowed cut is flagged", {
  # X1. Five samples with CD3+ cells, one without; its CD3 cut is a peer median.
  withr::local_seed(4)
  mk <- function(pos, src, thr = 1.5) {
    n <- 2000L
    x <- c(stats::rnorm(n * (1 - pos), 0, 0.3), stats::rnorm(n * pos, 3, 0.3))
    list(P = list(tmat = cbind(CD3 = x), thresholds = c(CD3 = thr),
                  details = list(CD3 = list(source = src))),
         g = list(masks = list(cd45_pos = rep(TRUE, length(x)))))
  }
  s <- list(a = mk(0.3, "valley_s8"), b = mk(0.35, "valley_s8"), c = mk(0.25, "valley_s8"),
            d = mk(0.3, "valley_s8"), e = mk(0.4, "valley_s8"), bad = mk(0.002, "peer_median"),
            dim = mk(0.002, "valley_s8"),
            # A stain that worked, whose tail cut went above its positive cells
            # (as CD16 above the neutrophils on conventional whole blood).
            tail = mk(0.3, "tailgate", thr = 4.5),
            # A failed stain whose own split fell inside the negatives (an
            # Otsu cut at 0.2 where the others sit at 1.5).
            split = mk(0.002, "otsu", thr = 0.2))
  pops <- lapply(s, `[[`, "P"); gates <- lapply(s, `[[`, "g")
  spec <- list(`T cells` = list(CD3 = "above"))
  r <- lineage_staining_check(pops, gates, spec)
  expect_true(r$suspect_failed_stain[r$sample_id == "bad"])
  expect_false(r$suspect_failed_stain[r$sample_id == "dim"])   # a density minimum: stain worked
  expect_true(r$cut_low_outlier[r$sample_id == "split"])
  expect_true(r$suspect_failed_stain[r$sample_id == "split"])
  expect_false(any(r$suspect_failed_stain[!r$sample_id %in% c("bad", "split")]))
  expect_lt(r$pct_above_cut[r$sample_id == "tail"], 0.1)
  expect_gt(r$pct_above_reference[r$sample_id == "tail"], 20)
  expect_equal(unique(r$reference_cut), 1.5)
  # The reference is taken within a panel; a panel with too few cuts at a
  # density minimum is not judged.
  r2 <- lineage_staining_check(pops, gates, spec,
                               panel = c(a = "p1", b = "p1", c = "p1", d = "p1", e = "p2",
                                         bad = "p2", dim = "p1", tail = "p1", split = "p2"))
  expect_true(all(is.na(r2$reference_cut[r2$sample_id %in% c("e", "bad", "split")])))
  expect_false(any(r2$suspect_failed_stain))
})

test_that("an unlabelled remainder with high side scatter is described", {
  # X5.
  n <- 100L
  lab <- c(rep("T cells", 60), rep("Other CD45+", 40))
  ssc <- c(rep(4, 60), rep(4.6, 40))
  pops <- list(s = list(scored = list(labels = lab)))
  gates <- list(s = list(masks = list(cd45_pos = rep(TRUE, n)),
                         scatter_gate = list(ssc_log10 = ssc)))
  u <- unlabelled_cells_table(pops, gates)
  expect_equal(u$pct_unlabelled, 40)
  expect_equal(u$ssc_ratio, round(10^0.6, 3))
})

test_that("a scatter gate without a debris minimum is skipped under auto-fix only", {
  withr::local_seed(4)
  ex <- cbind(F = 10^stats::rnorm(5000, 5, 0.08), S = 10^stats::rnorm(5000, 4.5, 0.15))
  sc <- list(`FSC-A` = 1L, `SSC-A` = 2L)
  expect_warning(g <- derive_scatter_gate(ex, sc), "60th percentile")
  expect_lt(mean(g$mask), 0.41); expect_equal(g$fsc_source, "quantile_fallback")
  expect_silent(h <- derive_scatter_gate(ex, sc, autofix = TRUE))
  expect_gt(mean(h$mask), 0.98); expect_equal(h$fsc_source, "skipped_autofix")
  expect_equal(h$fsc_not_applied, g$fsc_lo)
  # with debris the minimum is used, flag or not
  d <- rbind(ex, cbind(10^stats::rnorm(3000, 3.5, 0.2), 10^stats::rnorm(3000, 3, 0.2)))
  expect_equal(derive_scatter_gate(d, sc, autofix = TRUE), derive_scatter_gate(d, sc))
  expect_equal(derive_scatter_gate(d, sc)$fsc_source, "valley")
})

test_that("the percentile stays where the events below it have no CD45", {
  withr::local_seed(5)
  f <- stats::rnorm(5000, 5, 0.3); ex <- cbind(F = 10^f, S = 10^stats::rnorm(5000, 4.5, 0.15))
  sc <- list(`FSC-A` = 1L, `SSC-A` = 2L); gate <- function(cd45) suppressWarnings(
    derive_scatter_gate(ex, sc, autofix = TRUE, cd45 = cd45))$fsc_source
  small <- f < stats::quantile(f, 0.6)
  expect_equal(gate(stats::rnorm(5000, ifelse(small, 0, 5))), "quantile_fallback")
  expect_equal(gate(stats::rnorm(5000, 5)), "skipped_autofix")
  # small cells a little dimmer than large ones are still cells
  expect_equal(gate(stats::rnorm(5000, ifelse(small, 4.5, 5))), "skipped_autofix")
})

test_that("a cofactor at the edge of the search range is named", {
  expect_match(cofactor_at_bound(structure(5000, per_marker = c(a = 5000, b = 4990, c = 800))),
               "edge of the range searched")
  expect_match(cofactor_at_bound(structure(900, per_marker = c(a = 5000, b = 4990, c = 800))),
               "2 of 3 marker")
  expect_null(cofactor_at_bound(structure(150, per_marker = c(a = 140, b = 160))))
  expect_null(cofactor_at_bound(150))
})

test_that("forked workers are capped by memory, never below one", {
  n <- memory_safe_cores(8)
  expect_true(n >= 1L && n <= 8L)
  expect_identical(memory_safe_cores(1), 1L)
  expect_identical(memory_safe_cores(NULL), 1L)
})
