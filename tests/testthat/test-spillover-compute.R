# A spillover matrix from single stains. The controls are simulated from a known
# matrix, so the right answer is known.

S0 <- matrix(
    c(1, .20, .02, .05, 1, .30, .001, .08, 1),
    3,
    byrow = TRUE,
    dimnames = rep(list(c("FITC.A", "PE.A", "PE.Cy7.A")), 2)
)

# one control: 60% stained events in the main scatter population, 40% negative
stain <- function(
    i,
    S = S0,
    n = 4000,
    bright = 20000,
    seed = i,
    other = 0,
    volt = 400
) {
    set.seed(seed)
    d <- if (i > 0) {
        stats::rbinom(n, 1, .6) * stats::rlnorm(n, log(bright), .6)
    } else {
        rep(0, n)
    }
    x <- outer(d, if (i > 0) S[i, ] else rep(0, ncol(S)))
    x <- x + matrix(stats::rnorm(length(x), 100, 60), n)
    fsc <- stats::rnorm(n, 80000, 6000)
    ssc <- stats::rnorm(n, 40000, 4000)
    if (other > 0) {
        # a second cell type, brighter in the background
        k <- seq_len(round(other * n))
        x[k, ] <- x[k, ] + rep(c(0, 9000, 0), each = length(k))
        x[k, max(i, 1)] <- x[k, max(i, 1)] + 9000
        fsc[k] <- fsc[k] + 90000
        ssc[k] <- ssc[k] + 90000
    }
    ex <- cbind(fsc, ssc, x)
    colnames(ex) <- nm <- c("FSC.A", "SSC.A", colnames(S))
    list(
        exprs = ex,
        channel_names = nm,
        scatter_cols = c(`FSC-A` = 1L, `SSC-A` = 2L),
        marker_cols = stats::setNames(3:5, colnames(S)),
        margin = list(n = 0L),
        keywords = stats::setNames(
            as.list(rep(volt, 5)),
            paste0("$P", 1:5, "V")
        )
    )
}
ctls <- function(...) {
    list(
        unstained.fcs = stain(0),
        `FITC ctrl.fcs` = stain(1, ...),
        `PE ctrl.fcs` = stain(2),
        `PE-Cy7 ctrl.fcs` = stain(3)
    )
}

test_that("a known matrix is recovered from its single stains", {
    skip_if_not_installed("MASS")
    r <- compute_spillover(ctls(), unstained = "unstained.fcs")
    expect_true(r$complete)
    expect_equal(r$controls$detector, colnames(S0))
    expect_equal(unique(r$controls$detector_from), "file name")
    expect_lt(
        max(abs(r$matrix - S0[rownames(r$matrix), colnames(r$matrix)])),
        0.003
    )
    expect_equal(unname(diag(r$matrix)), rep(1, 3))
    # and the compensated control has nothing left in the other detectors
    x <- stain(3, seed = 99)$exprs[, colnames(S0)] %*%
        solve(r$matrix[colnames(S0), colnames(S0)])
    expect_lt(abs(stats::cor(x[, "PE.Cy7.A"], x[, "PE.A"])), 0.05)
})

test_that("without a detector in its file name a control goes to its brightest detector", {
    skip_if_not_installed("MASS")
    st <- ctls()
    names(st) <- c("unstained.fcs", "tube1.fcs", "tube2.fcs", "tube3.fcs")
    r <- compute_spillover(st, unstained = "unstained.fcs")
    expect_equal(r$controls$detector, colnames(S0))
    expect_equal(unique(r$controls$detector_from), "brightest detector")
    # a file name that contradicts the signal is used, and said
    names(st)[2:3] <- c("PE.fcs", "FITC.fcs")
    r <- compute_spillover(st, unstained = "unstained.fcs")
    expect_match(
        r$controls$warnings[1],
        "brightest on FITC.A, but the file name states PE.A"
    )
})

test_that("a control without signal is refused and leaves the matrix incomplete", {
    skip_if_not_installed("MASS")
    # Agreement cannot show it: without stain all three estimates agree on zero,
    # and with little stain all three are too small by the same share.
    for (b in c(0, 60, 150)) {
        r <- compute_spillover(ctls(bright = b), unstained = "unstained.fcs")
        expect_false(r$complete)
        expect_equal(r$missing, "FITC.A")
        expect_equal(r$controls$status, c("refused", "used", "used"))
        expect_match(
            r$controls$reason[1],
            "too dim: only [0-9]+% of its variation on FITC.A"
        )
        # the same without an unstained control
        expect_equal(compute_spillover(ctls(bright = b)[-1])$missing, "FITC.A")
    }
})

test_that("a control cut above most of its stained cells is not called dim", {
    skip_if_not_installed("MASS")
    st <- ctls()
    k <- 1:300 # a few very bright stained cells
    set.seed(3)
    d <- stats::rlnorm(300, log(120000), .2)
    st[[2]]$exprs[k, 3:5] <- outer(d, S0[1, ]) + stats::rnorm(900, 100, 60)
    r <- compute_spillover(st, unstained = "unstained.fcs")
    expect_true(r$complete)
    expect_gt(r$controls$signal_share[1], 0.99)
})

test_that("a second cell type among the events is caught by the comparison", {
    skip_if_not_installed("MASS")
    r <- compute_spillover(ctls(other = 0.45), unstained = "unstained.fcs")
    expect_equal(r$controls$status[1], "refused")
    expect_gt(r$controls$largest_difference[1], 0.05)
})

test_that("only required detectors can leave the matrix incomplete", {
    skip_if_not_installed("MASS")
    st <- ctls(bright = 0)
    r <- compute_spillover(
        st,
        required = c("PE.A", "PE.Cy7.A"),
        unstained = "unstained.fcs"
    )
    expect_true(r$complete)
    expect_setequal(colnames(r$matrix), c("PE.A", "PE.Cy7.A"))
    r <- compute_spillover(ctls()[-4], unstained = "unstained.fcs")
    expect_equal(r$missing, "PE.Cy7.A")
    expect_equal(
        unname(r$matrix["PE.Cy7.A", ]),
        as.numeric(colnames(r$matrix) == "PE.Cy7.A")
    )
})

test_that("of two controls the accepted one is used, then the brighter one", {
    skip_if_not_installed("MASS")
    st <- ctls()
    st$`FITC dim.fcs` <- stain(1, bright = 5000, seed = 11)
    r <- compute_spillover(st, unstained = "unstained.fcs")
    expect_equal(
        r$controls$status[r$controls$detector == "FITC.A"],
        c("used", "not used")
    )
    st$`FITC dim.fcs` <- stain(1, bright = 25000, other = 0.45, seed = 11)
    r <- compute_spillover(st, unstained = "unstained.fcs")
    expect_equal(
        r$controls$status[r$controls$detector == "FITC.A"],
        c("used", "refused")
    )
})

test_that("a control recorded at another voltage is refused", {
    skip_if_not_installed("MASS")
    set <- data.frame(detector = colnames(S0), voltage = 400, gain = NA_real_)
    expect_true(
        compute_spillover(
            ctls(),
            unstained = "unstained.fcs",
            settings = set
        )$complete
    )
    r <- compute_spillover(
        ctls(volt = 450),
        unstained = "unstained.fcs",
        settings = set
    )
    expect_equal(r$missing, "FITC.A")
    expect_match(r$controls$reason[1], "FITC.A voltage 450, samples 400")
})

test_that("file names state detectors as the instruments write them", {
    d <- c(
        "B.530.30.A",
        "PE.A",
        "PE.Cy7.A",
        "APC.A",
        "APC.Cy7.A",
        "PerCP.Cy5.5.A"
    )
    f <- function(x) d[detector_in_file_name(x, d)]
    expect_equal(
        f("Compensation Controls_B 530,2f,30 Stained Control.fcs"),
        "B.530.30.A"
    )
    expect_equal(
        f("Compensation Controls_PerCP-Cy5-5 Stained Control_004.fcs"),
        "PerCP.Cy5.5.A"
    )
    expect_equal(f("PE-Cy7 ctrl.fcs"), "PE.Cy7.A")
    expect_equal(f("CD4 PE.fcs"), "PE.A")
    expect_true(is.na(f("tube 7.fcs")))
})

# ---- from files, as the pipeline calls it -----------------------------------
write_ctl <- function(
    rd,
    path,
    labels = NULL,
    spill = NULL,
    cyt = "LSRII",
    names = NULL
) {
    ex <- rd$exprs
    colnames(ex) <- names %||%
        sub("[.]A$", "-A", sub("PE.Cy7", "PE-Cy7", colnames(ex), fixed = TRUE))
    ff <- flowCore::flowFrame(ex)
    pd <- flowCore::pData(flowCore::parameters(ff))
    pd$range <- 262144
    if (!is.null(labels)) {
        pd$desc <- c(NA, NA, labels)
    }
    flowCore::pData(flowCore::parameters(ff)) <- pd
    kw <- list(`$CYT` = cyt)
    if (!is.null(spill)) {
        kw$SPILL <- spill
    }
    flowCore::keyword(ff)[names(kw)] <- kw
    suppressWarnings(flowCore::write.FCS(ff, path))
}

test_that("the matrix is written, read back and applied; an unconfirmed one stops the run", {
    skip_if_not_installed("MASS")
    d <- withr::local_tempdir()
    dir.create(file.path(d, "c"))
    dir.create(file.path(d, "o"))
    own <- S0
    dimnames(own) <- list(NULL, c("FITC-A", "PE-A", "PE-Cy7-A"))
    smp <- file.path(d, "s.fcs")
    write_ctl(stain(2, seed = 5), smp, c("CD3", "CD4", "CD8"), own)
    st <- ctls()
    for (n in names(st)) {
        write_ctl(st[[n]], file.path(d, "c", n))
    }
    opt <- list(single_stains = file.path(d, "c"), outdir = file.path(d, "o"))
    p <- suppressMessages(run_compute_spillover(opt, smp))
    expect_equal(basename(p), "spillover_matrix.csv")
    M <- read_spillover_file(p)
    expect_equal(colnames(M), c("FITC-A", "PE-A", "PE-Cy7-A"))
    expect_lt(max(abs(M - S0)), 0.003)
    ck <- read.csv(file.path(d, "o", "spillover_check.csv"))
    expect_equal(nrow(ck), 6L)
    expect_lt(max(abs(ck$difference_to_file)), 0.003)
    attr(M, "origin") <- "matrix from single stains (--compute-spillover)"
    rd <- suppressMessages(read_fcs_resolved(smp))
    x <- suppressMessages(maybe_compensate(rd$exprs, rd$keywords, external = M))
    expect_equal(
        attr(x, "compensation"),
        "compensated, matrix from single stains (--compute-spillover)"
    )
    expect_equal(compensation_category(attr(x, "compensation")), "applied")

    file.remove(file.path(d, "c", "PE-Cy7 ctrl.fcs"))
    expect_error(
        suppressMessages(run_compute_spillover(opt, smp)),
        "no confirmed spillover for PE-Cy7-A [(]no control found for PE-Cy7-A[)]"
    )
    expect_true(file.exists(file.path(
        d,
        "o",
        "spillover_matrix_unconfirmed.csv"
    )))
    # a detector without a marker name in the samples needs no control
    write_ctl(stain(2, seed = 5), smp, c("CD3", "CD4", NA), own)
    expect_equal(
        basename(suppressMessages(run_compute_spillover(opt, smp))),
        "spillover_matrix.csv"
    )
})

test_that("spectral, unmixed and already compensated files are refused", {
    d <- withr::local_tempdir()
    dir.create(file.path(d, "c"))
    smp <- file.path(d, "s.fcs")
    opt <- list(single_stains = file.path(d, "c"), outdir = d)
    write_ctl(stain(1), smp, cyt = "Aurora")
    expect_error(run_compute_spillover(opt, smp), "spectral instrument")
    write_ctl(
        stain(1),
        smp,
        names = c("FSC-A", "SSC-A", "Comp-FITC-A", "Comp-PE-A", "Comp-PE-Cy7-A")
    )
    expect_error(run_compute_spillover(opt, smp), "already compensated")
    write_ctl(stain(1), smp)
    expect_error(run_compute_spillover(opt, smp), "no FCS file")
})

test_that("mass cytometry cannot be combined with it", {
    expect_error(
        check_mass_options(list(compute_spillover = TRUE)),
        "--compute-spillover"
    )
})
