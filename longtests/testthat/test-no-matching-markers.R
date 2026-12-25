# Files that name their dyes and not their markers leave a marker-based
# configuration without a single match. The run went on and stopped with
# "invalid 'y' type in 'x && y'" while writing its tables.

test_that("a run in which no population can be scored names the files' channels", {
    d <- withr::local_tempdir()
    suppressMessages(write_demo_cohort(file.path(d, "demo")))
    cfg <- file.path(d, "spec.yaml")
    writeLines(
        c(
            "populations:",
            "  Absent:",
            "    CD3: above",
            "    NotInPanel: above"
        ),
        cfg
    )
    expect_error(
        suppressWarnings(suppressMessages(utils::capture.output(run_cyraven(list(
            dir = file.path(d, "demo", "fcs"),
            outdir = file.path(d, "out"),
            config = cfg,
            no_session = TRUE,
            no_uncertainty = TRUE,
            no_acquisition_qc = TRUE,
            threads = 1,
            seed = 1
        ))))),
        "no population could be scored.*CD3"
    )
})
