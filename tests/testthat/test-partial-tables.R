# A container memory limit kills the run outright, which no tryCatch can catch.
# On an open spectral data set the kill came at STEP 4b, after every count was
# known, and nothing was on disk (todo O33). The counts are now written under a
# .partial name before 4b and replaced at STEP 7.

partial_test_files <- function(d) {
    fcs <- file.path(d, "fcs")
    dir.create(fcs)
    cof <- 150
    raw <- function(t) sinh(t) * cof
    for (s in c("A", "B", "C")) {
        n_l <- 2500
        n_m <- 1200
        n_n <- 900
        tm <- rbind(
            cbind(
                CD45 = stats::rnorm(n_l, 3.6, 0.2),
                CD3 = stats::rnorm(n_l, rep(c(0.3, 3), c(1000, 1500)), 0.3),
                CD14 = stats::rnorm(n_l, 0.3, 0.3)
            ),
            cbind(
                CD45 = stats::rnorm(n_m, 3.3, 0.2),
                CD3 = stats::rnorm(n_m, 0.3, 0.3),
                CD14 = stats::rnorm(n_m, 3.2, 0.25)
            ),
            cbind(
                CD45 = stats::rnorm(n_n, 0.4, 0.3),
                CD3 = stats::rnorm(n_n, 0.3, 0.3),
                CD14 = stats::rnorm(n_n, 0.3, 0.3)
            )
        )
        n <- nrow(tm)
        fsc <- stats::rnorm(n, rep(c(6e4, 9e4, 6e4), c(n_l, n_m, n_n)), 6e3)
        ssc <- stats::rnorm(n, rep(c(2e4, 5e4, 2e4), c(n_l, n_m, n_n)), 3e3)
        mat <- cbind(
            `FSC-A` = pmax(fsc, 100),
            `FSC-H` = pmax(fsc * stats::rnorm(n, 0.9, 0.02), 100),
            `SSC-A` = pmax(ssc, 100),
            `BV510-A` = raw(tm[, "CD45"]),
            `FITC-A` = raw(tm[, "CD3"]),
            `PE-A` = raw(tm[, "CD14"])
        )
        ff <- flowCore::flowFrame(mat)
        pd <- flowCore::pData(flowCore::parameters(ff))
        pd$desc <- c("FSC-A", "FSC-H", "SSC-A", "CD45", "CD3", "CD14")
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
            "  T cells:",
            "    CD3: above",
            "    CD14: below",
            "  Monocytes:",
            "    CD3: below",
            "    CD14: above"
        ),
        cfg
    )
    list(fcs = fcs, cfg = cfg, cofactor = cof)
}

partial_test_opts <- function(f, out, ...) {
    utils::modifyList(
        list(
            dir = f$fcs,
            outdir = out,
            config = f$cfg,
            cofactor = f$cofactor,
            no_session = TRUE,
            no_report = TRUE,
            no_group_tests = TRUE,
            no_heatmaps = TRUE,
            no_acquisition_qc = TRUE,
            no_marker_group_umaps = TRUE,
            no_miflowcyt = TRUE,
            umap_fast = TRUE,
            threads = 1,
            seed = 1
        ),
        list(...)
    )
}

test_that("counts are on disk before STEP 4b, and replaced when the run finishes", {
    skip_if_not_installed("flowCore")
    withr::local_seed(5)
    d <- withr::local_tempdir()
    f <- partial_test_files(d)

    done <- file.path(d, "done")
    suppressMessages(run_cyraven(partial_test_opts(
        f,
        done,
        no_uncertainty = TRUE
    )))
    expect_true(file.exists(output_path(done, "population_frequencies.csv")))
    expect_false(any(grepl(
        "\\.partial\\.csv$",
        list.files(done, recursive = TRUE)
    )))
    # the top of a finished run: step folders, reports, binary files
    expect_true(all(grepl(
        "^[0-9]{2}_[a-z_]+$|[.](html|rds|gz|uwot|RData)$",
        list.files(done)
    )))
    expect_true(file.exists(file.path(done, "00_run/txt/run_manifest.txt")))

    # A memory kill is not an R error. A condition without class "error" passes
    # the tryCatch around STEP 4b the same way, so the run stops right there.
    killed <- file.path(d, "killed")
    local_mocked_bindings(run_gate_uncertainty = function(...) {
        stop(structure(
            class = c("cyraven_test_kill", "condition"),
            list(message = "killed", call = NULL)
        ))
    })
    res <- tryCatch(
        suppressMessages(run_cyraven(partial_test_opts(f, killed))),
        cyraven_test_kill = function(e) "killed"
    )
    expect_identical(res, "killed")
    expect_false(file.exists(output_path(killed, "population_frequencies.csv")))
    part <- utils::read.csv(output_path(
        killed,
        "population_frequencies.partial.csv"
    ))
    full <- utils::read.csv(output_path(done, "population_frequencies.csv"))
    key <- c("sample_id", "population", "count", "pct_of_cd45_pos")
    expect_equal(part[, key], full[, key])
    gc_part <- utils::read.csv(output_path(killed, "gate_counts.partial.csv"))
    gc_full <- utils::read.csv(output_path(done, "gate_counts.csv"))
    expect_equal(gc_part, gc_full)
})
