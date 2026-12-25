# Cells with a continuous autofluorescence. M1 keeps a tenth of it, M2 had a
# tenth too much subtracted, M3 is clean; a quarter of cells express each.
af_state <- function(n = 8000, samples = 3) {
    reads <- gates <- pops <- list()
    for (i in seq_len(samples)) {
        withr::local_seed(i)
        af <- stats::rlnorm(n, log(3000), 0.9)
        m <- sapply(c(0.1, -0.1, 0), function(k) {
            stats::rnorm(n, 0, 100) +
                k * af +
                ifelse(stats::runif(n) < 0.25, 20000, 0)
        })
        s <- paste0("S", i)
        t <- seq_len(n) %% 2 == 0
        reads[[s]] <- list(
            af = cbind(
                `AF color 1` = af,
                `AF Index` = rep(c(1, 1, 2, 3), length.out = n)
            )
        )
        gates[[s]] <- list(masks = list(cd45_pos = rep(TRUE, n)))
        pops[[s]] <- list(
            tmat = `colnames<-`(asinh(m / 150), c("M1", "M2", "M3")),
            thresholds = stats::setNames(
                rep(asinh(3000 / 150), 3),
                c("M1", "M2", "M3")
            ),
            scored = list(masks = list(Even = t))
        )
    }
    list(r = reads, g = gates, p = pops)
}

test_that("a marker that keeps or lost autofluorescence is named, a clean one is not", {
    s <- af_state()
    x <- autofluorescence_spill(
        s$r,
        s$g,
        s$p,
        list(p = cyRAVEN:::make_transform("arcsinh", cofactor = 150)),
        c(S1 = "p", S2 = "p", S3 = "p"),
        list(p = 150)
    )
    v <- stats::setNames(x$pairs$verdict, x$pairs$marker)
    expect_match(v[["M1"]], "^rises with autofluorescence")
    expect_match(v[["M2"]], "^falls with autofluorescence")
    expect_identical(v[["M3"]], "no shift")
    expect_identical(unique(x$pairs$af_channel), "AF color 1") # never the index
    expect_equal(
        x$pairs$median_slope[x$pairs$marker == "M2"],
        -0.1,
        tolerance = 0.1
    )
    # markers are never sources here
    expect_false(any(c("M1", "M2", "M3") %in% x$per_sample$af_channel))
})

test_that("levels are given per sample and population", {
    s <- af_state(samples = 2)
    l <- autofluorescence_levels(
        s$r,
        s$g,
        s$p,
        dates = stats::setNames(as.Date("2024-03-01") + 0:1, c("S1", "S2"))
    )
    expect_identical(unique(l$channel), "AF color 1")
    expect_identical(l$population, rep(c("CD45+", "Even"), 2))
    expect_identical(l$n_cells, rep(c(8000L, 4000L), 2))
    expect_equal(
        l$median_af[1],
        stats::median(s$r$S1$af[, 1]),
        tolerance = 1e-4
    )
    expect_identical(l$acquisition_date[3], "2024-03-02")
})

test_that("the AutoSpectral index is counted, not averaged", {
    s <- af_state(samples = 1)
    i <- autofluorescence_index(s$r, s$g, s$p)
    a <- i[i$population == "CD45+", ]
    expect_identical(a$af_index, 1:3)
    expect_equal(a$pct_of_population, c(50, 25, 25))
    expect_null(autofluorescence_index(list(S1 = list(af = NULL)), s$g, s$p))
    expect_null(autofluorescence_levels(list(S1 = list(af = NULL)), s$g, s$p))
})

test_that("a file without autofluorescence channels beside files that have them is skipped", {
    # As read: every file carries af_cols, only those with the channels carry
    # af.
    s <- af_state(samples = 3)
    s$r$S2 <- list(af_cols = integer(0))
    s$r$S3 <- list(af_cols = c(`AF color 1` = 4L))
    expect_identical(
        unique(autofluorescence_levels(s$r, s$g, s$p)$sample_id),
        "S1"
    )
    expect_identical(
        unique(autofluorescence_index(s$r, s$g, s$p)$sample_id),
        "S1"
    )
    x <- autofluorescence_spill(
        s$r,
        s$g,
        s$p,
        list(p = cyRAVEN:::make_transform("arcsinh", cofactor = 150)),
        c(S1 = "p", S2 = "p", S3 = "p"),
        list(p = 150)
    )
    expect_identical(unique(x$per_sample$sample_id), "S1")
})
