# When --peer-cuts replaces a cut of a population, the cells of the population
# change. The cuts, pairs and contours inside it are then derived again on the
# new cells. Before, they were kept from the old ones: in one sample from 2
# events, where the population then held 2,961.

test_that("cuts within a parent are found on the parent a peer cut leaves", {
    skip_if_not_installed("flowCore")
    withr::local_seed(3)
    d <- withr::local_tempdir()
    fcs <- file.path(d, "fcs")
    dir.create(fcs)
    cof <- 150
    raw <- function(t) sinh(t) * cof
    ids <- sprintf("S%d", 1:6)
    for (s in ids) {
        n_l <- 3000
        n_m <- 1500
        n_n <- 1200
        n_d <- 300
        lym <- cbind(
            CD45 = stats::rnorm(n_l, 3.6, 0.2),
            CD3 = stats::rnorm(n_l, rep(c(0.3, 3), c(1200, 1800)), 0.3),
            CD14 = stats::rnorm(n_l, 0.3, 0.3),
            CD16 = stats::rnorm(n_l, rep(c(0.3, 2.5), c(2600, 400)), 0.3)
        )
        mono <- cbind(
            CD45 = stats::rnorm(n_m, 3.3, 0.2),
            CD3 = stats::rnorm(n_m, 0.3, 0.3),
            CD14 = stats::rnorm(n_m, 3.2, 0.25),
            CD16 = stats::rnorm(n_m, rep(c(0.4, 2.6), c(1100, 400)), 0.3)
        )
        if (s == "S6") {
            # no dip on CD14: one broad smear from the negatives into the
            # monocytes
            mono[, "CD14"] <- stats::runif(n_m, 0, 3.4)
            lym[, "CD14"] <- stats::runif(n_l, 0, 3.4)
        }
        # CD45-negative events with a lymphocyte's scatter, so CD45 has its dip,
        # and debris below them on FSC, so scatter has its own
        neg <- cbind(
            CD45 = stats::rnorm(n_n, 0.4, 0.3),
            CD3 = stats::rnorm(n_n, 0.3, 0.3),
            CD14 = stats::rnorm(n_n, 0.3, 0.3),
            CD16 = stats::rnorm(n_n, 0.3, 0.3)
        )
        deb <- cbind(
            CD45 = stats::rnorm(n_d, 0.3, 0.3),
            CD3 = 0,
            CD14 = 0,
            CD16 = 0
        )
        tm <- rbind(lym, mono, neg, deb)
        n <- nrow(tm)
        fsc <- c(
            stats::rnorm(
                n_l + n_m + n_n,
                rep(c(6e4, 9e4, 6e4), c(n_l, n_m, n_n)),
                rep(c(6e3, 8e3, 6e3), c(n_l, n_m, n_n))
            ),
            stats::rnorm(n_d, 8e3, 2e3)
        )
        ssc <- c(
            stats::rnorm(
                n_l + n_m + n_n,
                rep(c(2e4, 5e4, 2e4), c(n_l, n_m, n_n)),
                rep(c(3e3, 6e3, 3e3), c(n_l, n_m, n_n))
            ),
            stats::rnorm(n_d, 5e3, 1e3)
        )
        mat <- cbind(
            `FSC-A` = pmax(fsc, 100),
            `FSC-H` = pmax(fsc * stats::rnorm(n, 0.9, 0.02), 100),
            `SSC-A` = pmax(ssc, 100),
            `BV510-A` = raw(tm[, "CD45"]),
            `FITC-A` = raw(tm[, "CD3"]),
            `PE-A` = raw(tm[, "CD14"]),
            `APC-A` = raw(tm[, "CD16"])
        )
        ff <- flowCore::flowFrame(mat)
        pd <- flowCore::pData(flowCore::parameters(ff))
        pd$desc <- c("FSC-A", "FSC-H", "SSC-A", "CD45", "CD3", "CD14", "CD16")
        flowCore::pData(flowCore::parameters(ff)) <- pd
        suppressWarnings(flowCore::write.FCS(
            ff,
            file.path(fcs, paste0(s, ".fcs"))
        ))
    }
    cfg <- file.path(d, "spec.yaml")
    writeLines(
        c(
            "populations:",
            "  Monocytes:",
            "    CD3: below",
            "    CD14: above",
            "  CD16-low monocytes:",
            "    parent: Monocytes",
            "    CD16: below",
            "  Classical contour:",
            "    parent: Monocytes",
            "    contour:",
            "      markers: [CD14, CD16]",
            "      toward: [high, low]"
        ),
        cfg
    )
    out <- file.path(d, "out")
    suppressMessages(run_cyraven(list(
        dir = fcs,
        outdir = out,
        config = cfg,
        cofactor = cof,
        peer_cuts = TRUE,
        adaptive_gates = TRUE,
        no_session = TRUE,
        no_uncertainty = TRUE,
        no_report = TRUE,
        no_group_tests = TRUE,
        no_heatmaps = TRUE,
        no_acquisition_qc = TRUE,
        no_marker_group_umaps = TRUE,
        no_miflowcyt = TRUE,
        umap_fast = TRUE,
        threads = 1,
        seed = 1
    )))
    adj <- utils::read.csv(output_path(out, "gate_adjustments.csv"))
    # the planted case happened: S6's own CD14 cut was replaced from its peers
    expect_true(any(
        adj$sample_id == "S6" &
            adj$marker == "CD14" &
            adj$gate == "population cut"
    ))
    fr <- utils::read.csv(output_path(out, "population_frequencies.csv"))
    mono <- stats::setNames(
        fr$count[fr$population == "Monocytes"],
        fr$sample_id[fr$population == "Monocytes"]
    )
    w <- utils::read.csv(output_path(out, "thresholds_within_parents.csv"))
    w <- w[w$within == "Monocytes", ]
    expect_setequal(unique(w$sample_id), ids)
    # every cut within Monocytes, S6's included, was found on the Monocytes
    # counted
    expect_equal(w$n_parent_events, unname(mono[w$sample_id]))
    expect_true(all(is.finite(w$threshold[w$sample_id == "S6"])))
    cc <- utils::read.csv(output_path(out, "contour_cuts.csv"))
    expect_equal(cc$n_events, unname(mono[cc$sample_id]))
    expect_true(cc$fitted[cc$sample_id == "S6"])
    # each sample's rows keep their place in the file
    expect_identical(unique(cc$sample_id), unique(w$sample_id))
})
