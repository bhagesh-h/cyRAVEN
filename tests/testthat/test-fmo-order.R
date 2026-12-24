# The cut loop frees each sample's events after its own iteration. An FMO that
# came first in the loop was freed before the samples it controls were cut, so
# every later sample found an empty control and refused it as "too few control
# events": the cut then depended on the order of the files.

test_that("an FMO listed first still sets the cut of the samples after it", {
    skip_if_not_installed("flowCore")
    withr::local_seed(5)
    d <- withr::local_tempdir()
    fcs <- file.path(d, "fcs")
    dir.create(fcs)
    cof <- 150
    raw <- function(t) sinh(t) * cof
    ids <- c("A_FMO_CD16", "S1", "S2", "S3")
    for (s in ids) {
        n_c <- 4000
        n_n <- 800
        n_d <- 300
        fmo <- s == "A_FMO_CD16"
        # CD16 in the samples: one broad mode with a shoulder, no density
        # minimum; in the FMO the stain is missing, so only the negative mode is
        # there
        cd16 <- if (fmo) {
            stats::rnorm(n_c, 0.3, 0.35)
        } else {
            c(stats::rnorm(n_c - 600, 0.3, 0.35), stats::rnorm(600, 1.6, 0.5))
        }
        cells <- cbind(
            CD45 = stats::rnorm(n_c, 3.6, 0.2),
            CD3 = stats::rnorm(n_c, rep(c(0.3, 3), c(1600, n_c - 1600)), 0.3),
            CD16 = cd16
        )
        neg <- cbind(
            CD45 = stats::rnorm(n_n, 0.4, 0.3),
            CD3 = stats::rnorm(n_n, 0.3, 0.3),
            CD16 = stats::rnorm(n_n, 0.3, 0.3)
        )
        deb <- cbind(CD45 = stats::rnorm(n_d, 0.3, 0.3), CD3 = 0, CD16 = 0)
        tm <- rbind(cells, neg, deb)
        n <- nrow(tm)
        fsc <- c(stats::rnorm(n_c + n_n, 6e4, 6e3), stats::rnorm(n_d, 8e3, 2e3))
        ssc <- c(stats::rnorm(n_c + n_n, 2e4, 3e3), stats::rnorm(n_d, 5e3, 1e3))
        mat <- cbind(
            `FSC-A` = pmax(fsc, 100),
            `FSC-H` = pmax(fsc * stats::rnorm(n, 0.9, 0.02), 100),
            `SSC-A` = pmax(ssc, 100),
            `BV510-A` = raw(tm[, "CD45"]),
            `FITC-A` = raw(tm[, "CD3"]),
            `APC-A` = raw(tm[, "CD16"])
        )
        ff <- flowCore::flowFrame(mat)
        pd <- flowCore::pData(flowCore::parameters(ff))
        pd$desc <- c("FSC-A", "FSC-H", "SSC-A", "CD45", "CD3", "CD16")
        flowCore::pData(flowCore::parameters(ff)) <- pd
        suppressWarnings(flowCore::write.FCS(
            ff,
            file.path(fcs, paste0(s, ".fcs"))
        ))
    }
    sm <- file.path(d, "samples.csv")
    utils::write.csv(
        data.frame(
            file = paste0(ids, ".fcs"),
            sample_id = ids,
            is_control = c(TRUE, FALSE, FALSE, FALSE),
            fmo_for = c("CD16", NA, NA, NA)
        ),
        sm,
        row.names = FALSE,
        na = ""
    )
    cfg <- file.path(d, "spec.yaml")
    writeLines(
        c(
            "populations:",
            "  T cells:",
            "    CD3: above",
            "  CD16+ cells:",
            "    CD3: below",
            "    CD16: above"
        ),
        cfg
    )
    out <- file.path(d, "out")
    suppressMessages(run_cyraven(list(
        dir = fcs,
        samples = sm,
        outdir = out,
        config = cfg,
        cofactor = cof,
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
    th <- utils::read.csv(output_path(out, "thresholds_used.csv"))
    th <- th[th$marker == "CD16" & th$sample_id %in% c("S1", "S2", "S3"), ]
    expect_true(all(startsWith(th$source, "fmo_q995")))
    rf <- output_path(out, "controls_refused.csv")
    if (file.exists(rf)) {
        expect_false(any(grepl(
            "too few control events",
            utils::read.csv(rf)$reason
        )))
    }
})
