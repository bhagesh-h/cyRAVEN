# --write-config stops once the derived config is written. That early return
# skipped the flag the on.exit manifest writer reads, so a run that did exactly
# what was asked left run_manifest.txt saying "status: failed".

test_that("a write_config run is recorded as completed", {
  d <- withr::local_tempdir()
  suppressMessages(write_demo_cohort(file.path(d, "demo")))
  out <- file.path(d, "out")
  cfg <- file.path(d, "derived.yaml")
  suppressMessages(run_cyraven(list(
    dir = file.path(d, "demo", "fcs"), outdir = out,
    write_config = cfg, no_session = TRUE)))
  expect_true(file.exists(cfg))
  m <- readLines(output_path(out, "run_manifest.txt"))
  expect_true("status: completed" %in% m)
})
