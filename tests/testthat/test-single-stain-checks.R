# Single-stain controls as read objects: a primary detector PE, receivers B
# and C, and scatter. `spill` leaks into B; `af_shift` gives the positive cells
# (another cell type, larger on scatter) a higher background in B.
stain <- function(
    n = 8000,
    seed = 1,
    spill = 0.05,
    pe_pos = 40000,
    af_shift = 0,
    top = 262144,
    pos_share = 0.5
) {
    set.seed(seed)
    pos <- seq_len(n) <= n * pos_share
    # Two cell types: the positives are all the larger one; the negatives are
    # 30% the larger type and 70% the smaller. The larger type carries
    # `af_shift`.
    big <- pos | stats::runif(n) < 0.3
    fsc <- ifelse(big, rlnorm(n, log(90000), 0.1), rlnorm(n, log(40000), 0.1))
    ssc <- rlnorm(n, log(20000), 0.2)
    pe <- ifelse(pos, rnorm(n, pe_pos, 2000), rnorm(n, 0, 60))
    b <- rnorm(n, 0, 80) + spill * pe + ifelse(big, af_shift, 0)
    c3 <- rnorm(n, 0, 50)
    ex <- cbind(pe, b, c3, fsc, ssc)
    list(
        exprs = ex,
        marker_cols = c(PE = 1L, B = 2L, C = 3L),
        scatter_cols = c(`FSC-A` = 4L, `SSC-A` = 5L),
        channel_names = c("PE-A", "B-A", "C-A", "FSC-A", "SSC-A"),
        channel_range = c(
            `PE-A` = top,
            `B-A` = top,
            `C-A` = top,
            `FSC-A` = top,
            `SSC-A` = top
        )
    )
}

test_that("the spillover coefficient and its standard error are right", {
    est <- vapply(
        1:30,
        function(s) {
            r <- spillover_spreading_matrix(
                list(pe = stain(seed = s, n = 4000, af_shift = 0)),
                k = 0L
            )
            unlist(r[r$receiver_detector == "B-A", c("spill", "spill_se")])
        },
        numeric(2)
    )
    expect_lt(abs(mean(est[1, ]) - 0.05), 0.002)
    # the stated SE against the spread of estimates over 30 controls
    ratio <- mean(est[2, ]) / stats::sd(est[1, ])
    expect_gt(ratio, 0.6)
    expect_lt(ratio, 1.6)
})

test_that("a saturated or signal-less control is refused with the reason", {
    r <- spillover_spreading_matrix(
        list(sat = stain(pe_pos = 262000), ok = stain()),
        k = 0L
    )
    ct <- attr(r, "controls")
    expect_equal(ct$status[ct$control == "sat"], "refused")
    expect_match(ct$reason[ct$control == "sat"], "saturated")
    expect_false("sat" %in% r$control)
    expect_equal(ct$status[ct$control == "ok"], "used")
})

test_that("a control whose file name names another detector is warned about", {
    # named for PE but brighter on B: the control was assigned to the wrong tube
    r <- spillover_spreading_matrix(
        list(`PE_control.fcs` = stain(spill = 1.5), `PE ok.fcs` = stain()),
        k = 0L
    )
    ct <- attr(r, "controls")
    expect_match(
        ct$warnings[ct$control == "PE_control.fcs"],
        "names PE but .* brightest on B-A"
    )
    expect_equal(ct$warnings[ct$control == "PE ok.fcs"], "")
})

test_that("scatter-matched negatives remove a cell-type background difference", {
    r <- spillover_spreading_matrix(
        list(pe = stain(spill = 0.05, af_shift = 600)),
        k = 5L
    )
    b <- r[r$receiver_detector == "B-A", ]
    # unmatched: the shift reads as extra spillover (600 / 40000 = 0.015)
    expect_gt(b$spill - 0.05, 0.01)
    expect_lt(abs(b$spill_scatter_matched - 0.05), 0.004)
})

test_that("the secondary spill and SSI follow AutoSpectral against an unstained tube", {
    un <- stain(pos_share = 0, seed = 9)
    r <- spillover_spreading_matrix(
        list(pe = stain(spill = 0.05), unstained = un),
        unstained = "unstained",
        k = 0L
    )
    expect_false("unstained" %in% r$control)
    b <- r[r$receiver_detector == "B-A", ]
    expect_lt(abs(b$secondary_spill - 0.05), 0.005)
    expect_gt(b$secondary_ssi, 1)
    expect_lt(abs(r$secondary_ssi[r$receiver_detector == "C-A"]), 0.3)
})

test_that("the particle type is read from the scatter core", {
    r <- spillover_spreading_matrix(
        list(pe = stain()),
        k = 0L,
        core_reference = 0
    )
    expect_true(attr(r, "controls")$particle %in% c("bead-like", "cell-like"))
    r2 <- spillover_spreading_matrix(list(pe = stain()), k = 0L)
    expect_true(is.na(attr(r2, "controls")$particle))
})

test_that("the file-name check reads flowCore's make.names() detector names", {
    s <- stain(spill = 1.5) # brightest on the second detector
    s$channel_names <- c("PE.Cy7.A", "PE.A", "X..RB613...A", "FSC.A", "SSC.A")
    names(s$channel_range) <- s$channel_names
    ok <- s
    ok$exprs[, 2] <- ok$exprs[, 2] / 30 # brightest on PE.Cy7.A again
    r <- spillover_spreading_matrix(
        list(`PE-Cy7 ctrl.fcs` = s, `PE_Cy7 ok.fcs` = ok, `RB613 x.fcs` = ok),
        k = 0L
    )
    ct <- attr(r, "controls")
    expect_match(
        ct$warnings[ct$control == "PE-Cy7 ctrl.fcs"],
        "names PE.Cy7 but .* brightest on PE.A"
    )
    expect_equal(ct$warnings[ct$control == "PE_Cy7 ok.fcs"], "")
    expect_match(
        ct$warnings[ct$control == "RB613 x.fcs"],
        "names RB613 but .* brightest on PE.Cy7.A"
    )
})

test_that("with an unstained control, autofluorescence does not take the primary detector", {
    # A dim stain on PE; a third of the cells carry strong autofluorescence in
    # C.
    mk <- function(stained, seed) {
        s <- stain(
            seed = seed,
            pe_pos = if (stained) 1500 else 0,
            pos_share = 0.5
        )
        set.seed(seed + 100)
        s$exprs[, 3] <- rnorm(nrow(s$exprs), 0, 50) +
            ifelse(stats::runif(nrow(s$exprs)) < 0.3, 6000, 0)
        s
    }
    st <- list(`dim PE.fcs` = mk(TRUE, 1), `Unstained.fcs` = mk(FALSE, 2))
    r0 <- spillover_spreading_matrix(st["dim PE.fcs"], k = 0L)
    expect_equal(attr(r0, "controls")$source_detector, "C-A") # the old failure
    r1 <- spillover_spreading_matrix(st, unstained = "Unstained.fcs", k = 0L)
    expect_equal(attr(r1, "controls")$source_detector, "PE-A")
})

test_that("brighter-elsewhere is judged on the scatter-matched coefficient", {
    # Positives are the larger cell type with much more background in B. B rises
    # more than PE in the median (unmatched spill ~1.04) but PE keeps the higher
    # 99th percentile, so PE stays the primary.
    s <- stain(af_shift = 39500)
    r0 <- spillover_spreading_matrix(list(x = s), k = 0L)
    expect_match(attr(r0, "controls")$warnings, "brighter in B-A")
    r5 <- spillover_spreading_matrix(list(x = s), k = 5L)
    expect_false(grepl("brighter in", attr(r5, "controls")$warnings))
})

test_that("a name with a space between letters and digits is still found", {
    s <- stain()
    s$channel_names <- c("APC.Fire810.A", "APC.A", "C.A", "FSC.A", "SSC.A")
    names(s$channel_range) <- s$channel_names
    r <- spillover_spreading_matrix(
        list(`CD38 APC-Fire 810 (Cells).fcs` = s),
        k = 0L
    )
    expect_equal(attr(r, "controls")$warnings, "")
})

test_that("an autofluorescence channel is never taken as the primary", {
    s <- stain()
    s$exprs[, 3] <- s$exprs[, 3] + 90000 # AF brighter than the stain
    s$channel_names <- c("PE.A", "B.A", "AF.A", "FSC.A", "SSC.A")
    s$marker_cols <- c(PE = 1L, B = 2L, AF = 3L)
    names(s$channel_range) <- s$channel_names
    r <- spillover_spreading_matrix(list(x = s), k = 0L)
    expect_equal(attr(r, "controls")$source_detector, "PE.A")
})
