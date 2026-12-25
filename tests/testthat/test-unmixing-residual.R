# Simulated spectral data: 24 detectors, 6 dyes with Gaussian spectra.
sim <- function(n = 8000, shift = NULL, extra = 0, seed = 1) {
    withr::with_seed(seed, {
        det <- seq_len(24)
        spec <- function(p) exp(-(det - p)^2 / 8)
        M <- t(vapply(c(3, 7, 11, 15, 19, 23), spec, numeric(24)))
        S <- M
        if (!is.null(shift)) {
            S[2, ] <- spec(7 + shift)
        }
        X <- matrix(
            stats::rexp(n * 6, 1 / 20000) * stats::rbinom(n * 6, 1, 0.4),
            n
        )
        O <- X %*%
            S +
            outer(extra * stats::rexp(n, 1 / 3000), spec(5)) +
            matrix(stats::rnorm(n * 24, sd = 60), n)
        colnames(O) <- paste0("D", det, "-A")
        A <- O %*% pseudo_inverse(M)
        colnames(A) <- paste0("dye", 1:6, "-A")
        list(raw = O, unmixed = A, M = M, S = S)
    })
}

test_that("the matrix used is recovered and a shifted reference is named", {
    g <- sim()
    r <- unmixing_residual(g$raw, g$unmixed)
    expect_identical(r$status, "computed")
    expect_equal(unname(r$spectra), g$M, tolerance = 1e-8)
    expect_lt(max(r$dyes$residual_share), 0.01)
    # the true spectrum of dye 2 lies 0.6 detectors from its reference
    b <- sim(shift = 0.6)
    q <- unmixing_residual(b$raw, b$unmixed)
    expect_equal(unname(q$spectra), g$M, tolerance = 1e-8)
    expect_identical(which.max(q$dyes$residual_share), 2L)
    expect_true(q$dyes$readable[2])
    expect_true(all(q$dyes$residual_share[-2] < 0.02))
    # what is left is the part of the error outside the panel's own spectra
    P <- diag(24) - pseudo_inverse(g$M) %*% g$M
    want <- as.numeric((b$S[2, ] - g$M[2, ]) %*% P)
    expect_gt(stats::cor(want, q$residual_spectra[2, ]), 0.99)
})

test_that("a spectrum the matrix does not hold shows as one shared component", {
    a <- sim()
    b <- sim(extra = 1)
    ra <- unmixing_residual(a$raw, a$unmixed)$summary
    rb <- unmixing_residual(b$raw, b$unmixed)$summary
    expect_lt(ra$pc1_share, 0.1)
    expect_gt(rb$pc1_share, 0.5)
    expect_gt(rb$rmse_p99, 2 * ra$rmse_p99)
})

test_that("unmixing that was not one linear map is refused", {
    g <- sim(2000)
    W <- t(vapply(
        seq_len(nrow(g$raw)),
        function(i) {
            w <- 1 / pmax(abs(g$raw[i, ]), 100)
            as.numeric(solve(g$M %*% (w * t(g$M)), g$M %*% (w * g$raw[i, ])))
        },
        numeric(6)
    ))
    colnames(W) <- colnames(g$unmixed)
    r <- unmixing_residual(g$raw, W)
    expect_match(r$status, "not one matrix")
    expect_null(r$dyes)
    expect_match(
        unmixing_residual(g$raw[1:50, ], g$unmixed[1:50, ])$status,
        "too few events"
    )
})

test_that("raw files are paired by their events, not by name or count", {
    d <- withr::local_tempdir()
    dir.create(file.path(d, "raw"))
    dir.create(file.path(d, "um"))
    put <- function(m, f) {
        suppressWarnings(flowCore::write.FCS(flowCore::flowFrame(m), f))
    }
    for (i in 1:2) {
        g <- sim(1000, seed = i)
        tm <- cumsum(withr::with_seed(i, stats::rexp(1000)))
        put(
            cbind(g$raw, Time = tm),
            file.path(d, "raw", paste0("x", 3 - i, ".fcs"))
        )
        put(
            cbind(g$unmixed, Time = tm),
            file.path(d, "um", paste0("x", i, ".fcs"))
        )
    }
    g <- sim(900, seed = 3)
    put(cbind(g$unmixed, Time = 1:900), file.path(d, "um", "x3.fcs"))
    g <- sim(1000, seed = 4)
    put(cbind(g$unmixed, Time = 1:1000), file.path(d, "um", "x4.fcs"))
    p <- list.files(file.path(d, "um"), full.names = TRUE)
    names(p) <- paste0("s", 1:4)
    r <- run_unmixing_residual(p, file.path(d, "raw"))
    expect_identical(r$samples$raw_file, c("x2.fcs", "x1.fcs", NA, NA))
    expect_identical(r$samples$matrix_id, c(1L, 1L, NA, NA))
    expect_match(r$samples$status[3], "no raw file with 900 events")
    expect_match(r$samples$status[4], "none with the same events")
    f <- file.path(d, "f.png")
    expect_true(file.exists(fig_unmixing_residual(r, f)))
    expect_error(
        run_unmixing_residual(p, file.path(d, "none")),
        "directory not found"
    )
})
