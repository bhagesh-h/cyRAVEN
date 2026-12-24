# --write-config stops after writing the config. The manifest must then say
# that the run completed; it once said "status: failed".

test_that("a write_config run is recorded as completed", {
    d <- withr::local_tempdir()
    suppressMessages(write_demo_cohort(file.path(d, "demo")))
    out <- file.path(d, "out")
    cfg <- file.path(d, "derived.yaml")
    suppressMessages(run_cyraven(list(
        dir = file.path(d, "demo", "fcs"),
        outdir = out,
        write_config = cfg,
        no_session = TRUE
    )))
    expect_true(file.exists(cfg))
    m <- readLines(output_path(out, "run_manifest.txt"))
    expect_true("status: completed" %in% m)
})
