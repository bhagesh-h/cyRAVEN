# Subsampling that keeps rare cells, and calibration with beads
#
# Both change the reported numbers and are optional. The default is unchanged.

#' A common population and a rare one, well separated in marker space.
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

test_that("inverse-density weights are larger in sparse regions", {
    d <- rare_cohort()
    w <- density_weights(d$X, k = 20L, n_ref = 1000L)
    expect_length(w, nrow(d$X))
    expect_true(all(w >= 0))
    expect_gt(stats::median(w[d$is_rare]), stats::median(w[!d$is_rare]))
})

test_that("the rare draw over-represents the sparse population", {
    # In a uniform draw a population of 5% stays at 5%, too few cells here for a
    # cluster of its own.
    d <- rare_cohort()
    idx <- seq_len(nrow(d$X))
    n_take <- 1000L

    set.seed(1)
    unif <- sort(sample(idx, n_take))
    rare <- draw_subsample_rare(idx, d$X, n_take, seed = 1L)

    f_unif <- mean(d$is_rare[unif])
    f_rare <- mean(d$is_rare[rare$idx])
    expect_gt(f_rare, f_unif)
    expect_length(rare$idx, n_take)
    expect_length(rare$weight, n_take)
})

test_that("the sampling weight reweights the drawn cells back toward the truth", {
    # The weights are needed to calculate frequencies from the embedded cells.
    d <- rare_cohort()
    idx <- seq_len(nrow(d$X))
    r <- draw_subsample_rare(idx, d$X, 2000L, seed = 2L)

    truth <- mean(d$is_rare)
    naive <- mean(d$is_rare[r$idx])
    weighted <- sum(r$weight * d$is_rare[r$idx]) / sum(r$weight)
    # The weighted estimate is closer to the cohort's real composition than the
    # unweighted one taken over the same drawn cells.
    expect_lt(abs(weighted - truth), abs(naive - truth))
})

test_that("asking for everything returns everything, unweighted", {
    d <- rare_cohort(n_common = 400L, n_rare = 100L)
    idx <- seq_len(nrow(d$X))
    r <- draw_subsample_rare(idx, d$X, 10000L)
    expect_identical(r$idx, idx)
    expect_true(all(r$weight == 1))
})

test_that("the rare draw borrows and returns the RNG stream", {
    d <- rare_cohort()
    set.seed(123)
    before <- .Random.seed
    expected <- stats::runif(5)
    set.seed(123)
    invisible(draw_subsample_rare(seq_len(nrow(d$X)), d$X, 500L, seed = 7L))
    expect_identical(.Random.seed, before)
    expect_identical(stats::runif(5), expected)
})

test_that("weights are proportional to inverse density, not its d-th root", {
    # A3. In 2 dimensions a population with a 100-fold lower density has a
    # 100-fold larger r_k^d weight; r_k alone gave 10-fold.
    set.seed(2)
    dense <- matrix(stats::rnorm(8000, 0, 1), ncol = 2)
    # 10x the spread, 1/10 the cells
    sparse <- matrix(stats::rnorm(800, 20, 10), ncol = 2)
    w <- density_weights(rbind(dense, sparse), k = 20L, n_ref = 2000L)
    ratio <- stats::median(w[4001:4400]) / stats::median(w[1:4000])
    expect_gt(ratio, 300) # density ratio about 10 x 10^2 = 1000
})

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

# ---- bead calibration -------------------------------------------------------

#' A bead file: `n_pop` discrete populations at known linear intensities.
synth_beads <- function(
    peaks = c(500, 5000, 50000, 200000),
    n_each = 3000L,
    seed = 4
) {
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
    v <- unlist(lapply(peaks, function(p) p * 10^stats::rnorm(n_each, 0, 0.03)))
    cbind(FITC = v, OTHER = stats::runif(length(v), 1, 10))
}

test_that("bead populations are recovered in ascending order", {
    peaks <- c(500, 5000, 50000, 200000)
    b <- synth_beads(peaks)
    found <- bead_peaks(b[, "FITC"], n_expected = length(peaks))
    expect_length(found, length(peaks))
    expect_false(is.unsorted(found))
    # Within a few per cent of where they were planted.
    expect_true(all(abs(found - peaks) / peaks < 0.15))
})

test_that("a linear map to the assigned units is fitted and scored", {
    peaks <- c(500, 5000, 50000, 200000)
    b <- synth_beads(peaks)
    # Assigned values that are an exact linear function of the planted peaks, so
    # the fit must recover it.
    assigned <- data.frame(
        marker = "FITC",
        p1 = 2 * 500,
        p2 = 2 * 5000,
        p3 = 2 * 50000,
        p4 = 2 * 200000,
        stringsAsFactors = FALSE
    )
    cal <- fit_bead_calibration(b, c(FITC = 1L, OTHER = 2L), assigned)
    row <- cal[cal$marker == "FITC", ]
    expect_identical(row$verdict, "calibrated")
    expect_gt(row$r_squared, 0.99)
    expect_equal(row$slope, 2, tolerance = 0.1)
})

test_that("a channel whose fit does not hold is left in instrument units", {
    # A calibration with a poor fit is refused.
    b <- synth_beads(c(500, 5000, 50000, 200000))
    assigned <- data.frame(
        marker = "FITC",
        p1 = 1,
        p2 = 900,
        p3 = 20,
        p4 = 5,
        stringsAsFactors = FALSE
    )
    cal <- fit_bead_calibration(b, c(FITC = 1L), assigned)
    expect_identical(cal$verdict, "fit too poor to calibrate")

    out <- apply_bead_calibration(b, c(FITC = 1L), cal)
    expect_identical(out$applied, character(0))
    expect_identical(out$exprs, b)
})

test_that("a channel absent from the bead file is reported, not guessed", {
    b <- synth_beads()
    assigned <- data.frame(
        marker = "NOT_PRESENT",
        p1 = 1,
        p2 = 2,
        stringsAsFactors = FALSE
    )
    cal <- fit_bead_calibration(b, c(FITC = 1L), assigned)
    expect_identical(cal$verdict, "channel absent from the bead file")
    expect_identical(cal$n_peaks, 0L)
})

test_that("applying the calibration converts only the channels that passed", {
    peaks <- c(500, 5000, 50000, 200000)
    b <- synth_beads(peaks)
    assigned <- data.frame(
        marker = "FITC",
        p1 = 1000,
        p2 = 10000,
        p3 = 1e5,
        p4 = 4e5,
        stringsAsFactors = FALSE
    )
    cal <- fit_bead_calibration(b, c(FITC = 1L, OTHER = 2L), assigned)

    sample_ex <- cbind(FITC = c(500, 5000), OTHER = c(1, 2))
    out <- apply_bead_calibration(sample_ex, c(FITC = 1L, OTHER = 2L), cal)
    expect_identical(out$applied, "FITC")
    # FITC doubled, OTHER untouched.
    expect_equal(out$exprs[, "FITC"], c(1000, 10000), tolerance = 0.05 * 10000)
    expect_identical(out$exprs[, "OTHER"], sample_ex[, "OTHER"])
})

test_that("a long-form assigned table is accepted as readily as a wide one", {
    peaks <- c(500, 5000, 50000, 200000)
    b <- synth_beads(peaks)
    long <- data.frame(
        marker = "FITC",
        peak = 1:4,
        value = 2 * peaks,
        stringsAsFactors = FALSE
    )
    cal <- fit_bead_calibration(b, c(FITC = 1L), long)
    expect_identical(cal$verdict, "calibrated")
    expect_equal(cal$slope, 2, tolerance = 0.1)
})

test_that("an assigned table with no marker column is refused with a reason", {
    expect_error(
        fit_bead_calibration(
            synth_beads(),
            c(FITC = 1L),
            data.frame(p1 = 1, p2 = 2)
        ),
        "marker"
    )
})

test_that("a bead file without stain names is mapped to the samples by detector", {
    # The bead file resolves its channels to detector names; the samples resolve
    # the same detector to the marker it carries. Matching on marker names, as
    # before, mapped nothing.
    peaks <- c(500, 5000, 50000, 200000)
    b <- synth_beads(peaks)
    assigned <- data.frame(
        marker = "FITC-A",
        p1 = 1000,
        p2 = 10000,
        p3 = 1e5,
        p4 = 4e5,
        stringsAsFactors = FALSE
    )
    cal <- fit_bead_calibration(
        b,
        c(FITC.A = 1L, PE.A = 2L),
        assigned,
        channel_names = c("FITC.A", "PE.A")
    )
    expect_identical(cal$verdict, "calibrated")
    expect_identical(cal$channel, "FITC.A")
    sample_ex <- cbind(c(1, 2), c(500, 5000))
    out <- apply_bead_calibration(
        sample_ex,
        c(CD4 = 1L, CD3 = 2L),
        cal,
        channel_names = c("PE.A", "FITC.A")
    )
    expect_identical(out$applied, "FITC-A")
    expect_equal(out$exprs[, 2], c(1000, 10000), tolerance = 0.05 * 10000)
    expect_identical(out$exprs[, 1], sample_ex[, 1])
})

test_that("density weights match a full distance computation", {
    # S5. The block-to-reference distances give the same k-th neighbour distance
    # as dist() over all pairs.
    withr::local_seed(6)
    X <- matrix(stats::rnorm(600), ncol = 3)
    w <- density_weights(X, k = 5L, n_ref = 200L, seed = 1L)
    Xs <- sweep(X, 2, apply(X, 2, stats::mad), "/")
    set.seed(1)
    ref <- Xs[sample.int(200, 200), ]
    D <- as.matrix(stats::dist(rbind(Xs, ref)))[1:200, 201:400]
    rk <- apply(D, 1, function(r) sort(r)[5])
    lw <- 3 * log(rk)
    ref_w <- exp(lw - max(lw))
    expect_equal(w, unname(ref_w), tolerance = 1e-8)
})

test_that("the total cap keeps samples below the equalising level whole", {
    # X9. Proportional scaling cut every sample; water-filling caps only the
    # large ones.
    n <- c(a = 20000L, b = 20000L, c = 20000L, d = 6000L, e = 3000L)
    p <- plan_subsample(n, cap = 20000L, equalise = FALSE, total_cap = 40000L)
    expect_lte(sum(p), 40000L)
    expect_identical(unname(p[c("d", "e")]), c(6000L, 3000L))
    expect_true(all(p[c("a", "b", "c")] == p[["a"]]))
    expect_gte(sum(p), 40000L - 3L)
})
