test_that("files go to NN_step/format/, reports and binary files stay on top", {
    expect_equal(
        output_relpath("gate_counts.csv"),
        "02_gating/csv/gate_counts.csv"
    )
    expect_equal(
        output_relpath("thresholds_used.csv"),
        "02_gating/csv/thresholds_used.csv"
    )
    expect_equal(
        output_relpath("population_frequencies.png"),
        "04_populations/png/population_frequencies.png"
    )
    expect_equal(
        output_relpath("edger_nested_stats.csv"),
        "08_statistics/csv/edger_nested_stats.csv"
    )
    expect_equal(
        output_relpath("run_manifest.txt"),
        "00_run/txt/run_manifest.txt"
    )
    # a check's own statistics stay with the check
    expect_equal(
        output_relpath("batch_mixing_stats.csv"),
        "03_qc/csv/batch_mixing_stats.csv"
    )
    expect_equal(
        output_relpath("absolute_counts_stats.csv"),
        "07_counts/csv/absolute_counts_stats.csv"
    )
    for (f in c(
        "report.html",
        "explore_report.html",
        "cell_labels.csv.gz",
        "baseline.rds",
        "umap_model.uwot",
        "umap_model.uwot.meta.rds",
        "session_state.RData"
    )) {
        expect_equal(output_relpath(f), f)
    }
    # a name no rule covers is not moved
    expect_equal(output_relpath("run.log"), "run.log")
})

test_that("folders keep their files together in the layout", {
    expect_equal(
        output_relpath("gating_qc/S1.png"),
        "02_gating/png/gating_qc/S1.png"
    )
    expect_equal(
        output_relpath("filtered_fcs/06_cd45/S1.fcs"),
        "10_filtered_fcs/fcs/06_cd45/S1.fcs"
    )
    expect_equal(
        output_relpath("explore/explore_findings.csv"),
        "11_explore/csv/explore_findings.csv"
    )
    expect_equal(
        output_relpath("by_timepoint/d0/umap_markers.png"),
        "12_by_timepoint/png/d0/umap_markers.png"
    )
    # a folder another program reads stays as it is
    expect_equal(
        output_relpath("catalyst/panel_1/fcs/S1.fcs"),
        "09_exports/catalyst/panel_1/fcs/S1.fcs"
    )
    expect_equal(
        output_relpath("catalyst/panel_1/cyraven_sce.rds"),
        "09_exports/catalyst/panel_1/cyraven_sce.rds"
    )
    # a folder written once per panel goes where the plain one goes
    expect_equal(
        output_relpath("marker_umaps_by_group_panel_2/umap_CD3.png"),
        "06_embedding/png/marker_umaps_by_group_panel_2/umap_CD3.png"
    )
    expect_equal(
        output_relpath("marker_umaps_by_group_panel_2"),
        "marker_umaps_by_group_panel_2"
    )
    # already in the layout: unchanged
    expect_equal(
        output_relpath("02_gating/csv/gate_counts.csv"),
        "02_gating/csv/gate_counts.csv"
    )
})

test_that("the flat path of every file in the layout is recovered", {
    flat <- c(
        "gate_counts.csv",
        "gating_qc/S1.png",
        "filtered_fcs/06_cd45/S1.fcs",
        "explore/explore_findings.csv",
        "explore/explore_marker_umaps_by_group/umap_CD3_by_group.png",
        "by_timepoint/d0/umap_markers.png",
        "catalyst/panel_1/md.csv",
        "declared_gates/S1.gatingml.xml",
        "cluster_gates.gatingml.xml",
        "report.html"
    )
    expect_equal(output_flat_relpath(output_relpath(flat)), flat)
})

test_that("organise_outputs moves the files, and readers find them before and after", {
    od <- tempfile("res")
    dir.create(file.path(od, "gating_qc"), recursive = TRUE)
    dir.create(file.path(od, "by_timepoint", "d0"), recursive = TRUE)
    for (f in c(
        "gate_counts.csv",
        "umap_markers.png",
        "umap_markers_d0.png",
        "report.html",
        "cell_labels.csv.gz",
        "gating_qc/S1.png",
        "by_timepoint/d0/umap_markers.png",
        "run.log"
    )) {
        writeLines("x", file.path(od, f))
    }
    before <- output_list(od, "^umap_markers.*[.]png$")
    expect_equal(output_find(od, "gate_counts.csv"), "gate_counts.csv")

    organise_outputs(od)
    expect_true(file.exists(file.path(od, "02_gating/csv/gate_counts.csv")))
    expect_true(file.exists(file.path(od, "02_gating/png/gating_qc/S1.png")))
    expect_true(file.exists(file.path(
        od,
        "12_by_timepoint/png/d0/umap_markers.png"
    )))
    expect_false(dir.exists(file.path(od, "gating_qc")))
    expect_false(dir.exists(file.path(od, "by_timepoint")))
    expect_setequal(
        list.files(od),
        c(
            "02_gating",
            "06_embedding",
            "12_by_timepoint",
            "report.html",
            "cell_labels.csv.gz",
            "run.log"
        )
    )

    expect_equal(output_list(od, "^umap_markers.*[.]png$"), before)
    expect_equal(output_list(od, dir = "gating_qc"), "S1.png")
    expect_equal(output_list_dirs(od, "by_timepoint"), "d0")
    expect_equal(
        output_find(od, "gate_counts.csv"),
        "02_gating/csv/gate_counts.csv"
    )
    expect_true(file.exists(output_path(od, "gating_qc/S1.png")))

    # a rerun into the same folder replaces the file in the layout
    writeLines("y", file.path(od, "gate_counts.csv"))
    organise_outputs(od)
    expect_equal(readLines(file.path(od, "02_gating/csv/gate_counts.csv")), "y")
    expect_false(file.exists(file.path(od, "gate_counts.csv")))
})

test_that("the list of written files lives in 00_run/txt and is read from there", {
    od <- tempfile("res")
    dir.create(od)
    t0 <- Sys.time()
    writeLines("x", file.path(od, "gate_counts.csv"))
    organise_outputs(od)
    tidy_run_outputs(od, t0)
    expect_true(file.exists(file.path(od, "00_run/txt/run_outputs.txt")))
    expect_false(file.exists(file.path(od, "run_outputs.txt")))
    expect_equal(read_run_outputs(od), "02_gating/csv/gate_counts.csv")
})

test_that("an export in the layout is not read back as a sample", {
    od <- tempfile("res")
    dir.create(file.path(od, "00_run/txt"), recursive = TRUE)
    dir.create(file.path(od, "10_filtered_fcs/fcs/06_cd45"), recursive = TRUE)
    writeLines("x", file.path(od, "00_run/txt/run_manifest.txt"))
    f <- file.path(od, "10_filtered_fcs/fcs/06_cd45/S1.fcs")
    writeLines("x", f)
    g <- file.path(od, "S2.fcs")
    writeLines("x", g)
    expect_equal(is_cyraven_export(c(f, g), od), c(TRUE, FALSE))
})

test_that("files older than the run are not moved as if it wrote them", {
    od <- tempfile("res")
    dir.create(od)
    writeLines("old", file.path(od, "staining_qc.csv"))
    Sys.setFileTime(file.path(od, "staining_qc.csv"), Sys.time() - 3600)
    t0 <- Sys.time() - 1
    writeLines("new", file.path(od, "gate_counts.csv"))
    organise_outputs(od, since = t0)
    expect_true(file.exists(file.path(od, "02_gating/csv/gate_counts.csv")))
    expect_true(file.exists(file.path(od, "staining_qc.csv")))
})

test_that("during a run, out_file() writes each file into its step folder", {
    # out_file() writes single slashes; tempdir() on macOS holds a double one
    tmp <- gsub("/+", "/", tempdir())
    od <- tempfile("res", tmpdir = tmp)
    dir.create(od)
    f <- function() {
        local_output_root(od)
        list(
            csv = out_file(od, "thresholds_used.csv"),
            page = out_file(file.path(od, "gating_qc"), "S1.png"),
            fcs = out_file(file.path(od, "filtered_fcs"), "06_cd45/S1.fcs"),
            ev = out_file(file.path(od, "filtered_fcs"), "event_filter.csv.gz"),
            tp = out_file(
                file.path(od, "by_timepoint", "d0"),
                "umap_markers.png"
            ),
            top = out_file(od, "report.html"),
            elsewhere = out_file(tmp, "x.csv"),
            bundle = out_dir(od, "catalyst", "panel_1"),
            pages = out_dir(od, "declared_gates", format = "xml")
        )
    }
    p <- f()
    expect_equal(p$csv, file.path(od, "02_gating/csv/thresholds_used.csv"))
    expect_true(dir.exists(file.path(od, "02_gating/csv")))
    expect_equal(p$page, file.path(od, "02_gating/png/gating_qc/S1.png"))
    expect_equal(p$fcs, file.path(od, "10_filtered_fcs/fcs/06_cd45/S1.fcs"))
    expect_equal(p$ev, file.path(od, "event_filter.csv.gz"))
    expect_equal(p$tp, file.path(od, "12_by_timepoint/png/d0/umap_markers.png"))
    expect_equal(p$top, file.path(od, "report.html"))
    expect_equal(p$elsewhere, file.path(tmp, "x.csv"))
    expect_equal(p$bundle, file.path(od, "09_exports/catalyst/panel_1"))
    expect_equal(p$pages, file.path(od, "09_exports/xml/declared_gates"))
    # the setting ends with the function that set it, and outside a run a path
    # is file.path()'s
    expect_null(getOption("cyraven.output_root"))
    expect_equal(
        out_file(od, "thresholds_used.csv"),
        file.path(od, "thresholds_used.csv")
    )
})
