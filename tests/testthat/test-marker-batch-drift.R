# Differences of a marker between batches
#
# A marker that was measured differently between batches is named, and the
# others are not.

#' Cells in two batches. `shift` displaces CD4 in batch B only; `spread`
#' multiplies its scale in batch B without moving its centre.
drift_cells <- function(shift = 0, spread = 1, n = 3000L, seed = 5) {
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
    data.frame(
        sample_id = rep(c("S1", "S2"), each = n),
        batch = rep(c("A", "B"), each = n),
        CD4 = c(stats::rnorm(n, 2, 1), stats::rnorm(n, 2 + shift, 1 * spread)),
        CD8 = stats::rnorm(2 * n, 1, 1),
        stringsAsFactors = FALSE
    )
}

test_that("the distance is zero for identical samples and grows with separation", {
    x <- stats::rnorm(4000)
    expect_equal(emd_1d(x, x), 0)
    # A pure location shift of d moves every quantile by d, so the distance is
    # d.
    expect_equal(emd_1d(x, x + 2), 2, tolerance = 1e-8)
    expect_gt(emd_1d(x, x + 3), emd_1d(x, x + 1))
})

test_that("too few events returns NA rather than a distance", {
    expect_true(is.na(emd_1d(stats::rnorm(5), stats::rnorm(4000))))
    expect_true(is.na(emd_1d(numeric(0), numeric(0))))
})

test_that("a marker that shifted between batches is flagged and one that did not is not", {
    d <- marker_batch_drift(drift_cells(shift = 2), "batch", min_cells = 100L)
    expect_s3_class(d, "data.frame")
    rownames(d) <- d$marker

    expect_identical(d["CD4", "verdict"], "differs between batches")
    expect_identical(d["CD8", "verdict"], "consistent")
    # The shifted marker sorts first, because the table is ordered by the scaled
    # distance and a reader should meet the worst channel before the others.
    expect_identical(d$marker[1], "CD4")
    expect_gt(d["CD4", "emd_over_mad"], d["CD8", "emd_over_mad"])
    expect_identical(d["CD4", "worst_pair"], "A vs B")
})

test_that("drift in spread alone is caught, which a threshold test cannot see", {
    # Batch B has the same centre and a much wider distribution. The cut can be
    # at the same place in both, so stats_threshold_drift() does not show it.
    d <- marker_batch_drift(
        drift_cells(shift = 0, spread = 3),
        "batch",
        min_cells = 100L
    )
    rownames(d) <- d$marker
    expect_identical(d["CD4", "verdict"], "differs between batches")
    expect_identical(d["CD8", "verdict"], "consistent")
})

test_that("nothing is flagged when the batches agree", {
    d <- marker_batch_drift(drift_cells(shift = 0), "batch", min_cells = 100L)
    expect_true(all(d$verdict == "consistent"))
})

test_that("structural channels are never treated as markers", {
    cl <- drift_cells(shift = 2)
    cl$`FSC-A` <- stats::runif(nrow(cl))
    cl$umap_1 <- stats::runif(nrow(cl))
    cl$event_index <- seq_len(nrow(cl))
    d <- marker_batch_drift(cl, "batch", min_cells = 100L)
    expect_setequal(d$marker, c("CD4", "CD8"))
})

test_that("a single batch is not a comparison", {
    cl <- drift_cells()
    cl$batch <- "A"
    expect_null(marker_batch_drift(cl, "batch", min_cells = 100L))
    # Nor is a batch too small to describe a distribution.
    expect_null(marker_batch_drift(drift_cells(), "batch", min_cells = 1e6))
    expect_null(marker_batch_drift(drift_cells(), "not_a_column"))
    expect_null(marker_batch_drift(NULL, "batch"))
})

test_that("the drift scan leaves the random stream unchanged", {
    # Same hazard as the uncertainty code: this subsamples each batch, and
    # run_cyraven() seeds once for the whole run.
    cl <- drift_cells(shift = 2, n = 5000L)
    set.seed(123)
    before <- .Random.seed
    expected <- stats::runif(5)
    set.seed(123)
    invisible(marker_batch_drift(
        cl,
        "batch",
        max_cells = 1000L,
        min_cells = 100L
    ))
    expect_identical(.Random.seed, before)
    expect_identical(stats::runif(5), expected)
})

test_that("the threshold test accepts a batch map as readily as a group map", {
    # This is the claim that made the threshold half of the feature free: the
    # function was always generic in its grouping vector.
    thr <- data.frame(
        sample_id = sprintf("S%02d", 1:8),
        marker = "CD4",
        threshold = c(1.0, 1.1, 0.9, 1.05, 3.0, 3.1, 2.9, 3.05),
        source = "valley",
        stringsAsFactors = FALSE
    )
    thr <- rbind(thr, transform(thr, marker = "CD8", threshold = rep(2, 8)))
    bmap <- stats::setNames(
        rep(c("run1", "run2"), each = 4),
        sprintf("S%02d", 1:8)
    )

    out <- stats_threshold_drift(thr, bmap)
    rownames(out) <- out$marker
    expect_lt(out["CD4", "p_value"], 0.05)
    expect_gt(out["CD4", "gap_over_sd"], out["CD8", "gap_over_sd"])
})

test_that("a sample attribute joined onto the cells is not tested as a marker", {
    # A column that is constant within every sample, such as an age joined from
    # the sample sheet, describes the donor. It was once reported as a
    # difference between batches.
    d <- drift_cells(shift = 0)
    d$age_years <- ifelse(d$sample_id == "S1", 40, 75)
    out <- marker_batch_drift(d, "batch", min_cells = 100L)
    expect_false("age_years" %in% out$marker)
    expect_setequal(out$marker, c("CD4", "CD8"))
    # An explicit marker list is still honoured as given.
    out2 <- marker_batch_drift(d, "batch", markers = "CD8", min_cells = 100L)
    expect_identical(out2$marker, "CD8")
})

test_that("the scaled distance grows with the shift instead of levelling off", {
    # A7. Scaled by the pooled MAD, two batches shifted by 5 within-batch SDs
    # read about 1.35, the same as a shift of 20. The within-batch MAD keeps the
    # ratio proportional to the shift.
    d5 <- marker_batch_drift(drift_cells(shift = 5), "batch", min_cells = 100L)
    d20 <- marker_batch_drift(
        drift_cells(shift = 20),
        "batch",
        min_cells = 100L
    )
    r5 <- d5$emd_over_mad[d5$marker == "CD4"]
    r20 <- d20$emd_over_mad[d20$marker == "CD4"]
    expect_gt(r20 / r5, 3)
    expect_true("within_batch_mad" %in% names(d5))
})

test_that("a marker at background is not called different on ion counts", {
    set.seed(9)
    cnt <- function(n, z) {
        asinh(ifelse(stats::runif(n) < z, 0, stats::rexp(n, 1)) / 5)
    }
    cells <- data.frame(
        sample_id = rep(c("a", "b", "c", "d"), each = 500),
        batch = rep(c("1", "2"), each = 1000),
        CD14 = c(cnt(1000, 0.9), cnt(1000, 0.8))
    )
    raw <- marker_batch_drift(cells, "batch", markers = "CD14", resolution = 0)
    floored <- marker_batch_drift(
        cells,
        "batch",
        markers = "CD14",
        resolution = asinh(1 / 5)
    )
    # unfloored the MAD is 0 and the ratio cannot be formed at all
    expect_identical(raw$verdict, "not comparable")
    expect_true(is.finite(floored$emd_over_mad))
    expect_identical(floored$verdict, "consistent")
})
