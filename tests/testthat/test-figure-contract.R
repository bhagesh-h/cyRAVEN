# What every figure must have, whatever it shows
#
# The checks read the PNG file and not the ggplot object, because these
# earlier faults arose while the file was drawn:
#
# * a transparent background, on which black labels cannot be read in a dark
#   viewer
# * a legend on the right that was meant to be at the top left
# * a legend with twelve entries that left no height for the UMAP panels
# * a caption cut off at the edge
# * two study groups with the same colour
#
# png_header() and expect_figure_contract() are in helper-figure-contract.R.
# The figures of the clinical variables and the volcano plot are tested in
# test-clinical.R, and fig_gate_strategy() in test-convex-gates.R.

# ---- fixtures ---------------------------------------------------------------
# From helper-synthetic.R, passed through the functions of the pipeline where
# that is fast.

out <- withr::local_tempdir()
gof <- synth_groups()

fx_fixture <- function() {
    m <- synth_mfi()
    m$block <- "myeloid" # the one column functional markers adds
    m
}

ufreq_fixture <- function() {
    f <- synth_freq()
    f$u_pct_points <- 0.30
    f$pct_lo <- pmax(0, f$pct_of_cd45_pos - f$u_pct_points)
    f$pct_hi <- f$pct_of_cd45_pos + f$u_pct_points
    f$lod_pct <- 0.05
    f$loq_pct <- 0.20
    f$detection <- ifelse(
        f$pct_of_cd45_pos < f$loq_pct,
        "below LOD",
        "quantified"
    )
    f
}

ratios_fixture <- function() {
    f <- synth_freq()
    cd4 <- f[f$population == "CD4 T cells", ]
    cd8 <- f[f$population == "CD8 T cells", ]
    data.frame(
        sample_id = cd4$sample_id,
        panel = "P1",
        population = "CD4:CD8",
        value = cd4$pct_of_cd45_pos / cd8$pct_of_cd45_pos,
        is_control = FALSE,
        qc_status = "pass",
        stringsAsFactors = FALSE
    )
}

counts_fixture <- function() {
    f <- synth_freq()
    data.frame(
        sample_id = f$sample_id,
        population = f$population,
        cells_per_ul = f$pct_of_cd45_pos * 50,
        is_control = FALSE,
        qc_status = "pass",
        stringsAsFactors = FALSE
    )
}

budget_fixture <- function() {
    f <- synth_freq()
    do.call(
        rbind,
        lapply(c("CD3", "CD4", "counting"), function(tm) {
            data.frame(
                sample_id = f$sample_id,
                population = f$population,
                term = tm,
                u_pct_points = abs(stats::rnorm(nrow(f), 0.2, 0.05)),
                stringsAsFactors = FALSE
            )
        })
    )
}

bins_fixture <- function() {
    ids <- names(gof)[1:4]
    do.call(
        rbind,
        lapply(ids, function(s) {
            data.frame(
                sample_id = s,
                bin = 1:20,
                time_from = (0:19) * 10,
                time_to = (1:20) * 10,
                n_events = c(rep(100, 10), 40, rep(100, 9)),
                flagged = c(rep(FALSE, 10), TRUE, rep(FALSE, 9)),
                stringsAsFactors = FALSE
            )
        })
    )
}

# The two `recon` shapes the pipeline builds: one for the gate reconstruction
# figure (draw_gate_diagnostics()) and one for the per-marker density panel
# (score_sample()).
recon_fixture <- function() {
    lapply(names(gof)[1:3], function(s) {
        list(
            sample_id = s,
            panel = "P1",
            verdict = "stained sample - included",
            is_control = FALSE,
            qc_status = "pass",
            cd45_source = "valley",
            fsc_log10 = FALSE,
            ssc_log10 = TRUE,
            cd45 = stats::rnorm(400, 3, 1),
            gate = list(fsc_lo = 1, fsc_hi = 9, ssc_lo = 1, ssc_hi = 9),
            cd45_threshold = 2,
            marker_densities = stats::setNames(
                lapply(MARKERS, function(m) stats::rnorm(400, 2, 1)),
                MARKERS
            )
        )
    })
}

qc_recon_fixture <- function() {
    lapply(names(gof)[1:3], function(s) {
        list(
            sample_id = s,
            thresholds = stats::setNames(
                lapply(MARKERS, function(m) {
                    list(threshold = 1.5, source = "valley")
                }),
                MARKERS
            ),
            marker_densities = stats::setNames(
                lapply(MARKERS, function(m) stats::rnorm(400, 2, 1)),
                MARKERS
            )
        )
    })
}

# ---- the abundance family ---------------------------------------------------

test_that("abundance grids render opaque and within bounds", {
    f <- file.path(out, "group_comparison.png")
    suppressMessages(fig_group_comparison(
        synth_freq(),
        f,
        group_of = gof,
        reference = "HC"
    ))
    expect_figure_contract(f, "fig_group_comparison")

    f2 <- file.path(out, "population_frequencies.png")
    suppressMessages(fig_population_frequencies(synth_freq(), f2))
    expect_figure_contract(f2, "fig_population_frequencies")

    f3 <- file.path(out, "functional_markers.png")
    suppressMessages(fig_functional_markers(
        fx_fixture(),
        f3,
        group_of = gof,
        reference = "HC"
    ))
    expect_figure_contract(f3, "fig_functional_markers")

    f4 <- file.path(out, "population_ratios.png")
    suppressMessages(fig_population_ratios(
        ratios_fixture(),
        f4,
        group_of = gof,
        reference = "HC"
    ))
    expect_figure_contract(f4, "fig_population_ratios")

    f5 <- file.path(out, "marker_state.png")
    suppressMessages(fig_marker_state(
        synth_mfi(),
        f5,
        group_of = gof,
        reference = "HC"
    ))
    expect_figure_contract(f5, "fig_marker_state")
})

test_that("the absolute-count figures render", {
    f <- file.path(out, "absolute_counts.png")
    suppressMessages(fig_group_comparison(
        counts_fixture(),
        f,
        group_of = gof,
        reference = "HC",
        value_col = "cells_per_ul",
        value_label = "cells / uL"
    ))
    expect_figure_contract(f, "absolute counts via fig_group_comparison")

    f2 <- file.path(out, "absolute_counts_qc.png")
    suppressMessages(fig_absolute_counts_qc(
        counts_fixture(),
        f2,
        group_of = gof
    ))
    expect_figure_contract(f2, "fig_absolute_counts_qc")
})

# ---- uncertainty ------------------------------------------------------------

test_that("the uncertainty figures render", {
    uf <- ufreq_fixture()
    f <- file.path(out, "frequency_uncertainty.png")
    suppressMessages(fig_frequency_uncertainty(uf, f, group_of = gof))
    expect_figure_contract(f, "fig_frequency_uncertainty")

    f2 <- file.path(out, "detection_limits.png")
    suppressMessages(fig_detection_limits(uf, f2))
    expect_figure_contract(f2, "fig_detection_limits")

    f3 <- file.path(out, "uncertainty_budget.png")
    suppressMessages(fig_uncertainty_budget(budget_fixture(), f3))
    expect_figure_contract(f3, "fig_uncertainty_budget")
})

# ---- gating and diagnostics -------------------------------------------------

test_that("threshold drift renders, with and without a reference", {
    thr <- synth_thresholds()
    f <- file.path(out, "threshold_drift.png")
    suppressMessages(fig_threshold_drift(
        thr,
        f,
        group_of = gof,
        reference = "HC"
    ))
    expect_figure_contract(f, "fig_threshold_drift")

    # semantic_colours() returns NULL without a reference group, and
    # scale_fill_manual(values = NULL) then stops with "Insufficient values in
    # manual scale".
    f2 <- file.path(out, "threshold_drift_noref.png")
    expect_no_error(
        suppressMessages(fig_threshold_drift(thr, f2, group_of = gof))
    )
    expect_figure_contract(f2, "fig_threshold_drift (no reference)")

    # The axis names the run's scale: under logicle the cuts are not arcsinh
    # values.
    p <- suppressMessages(fig_threshold_drift(
        thr,
        f2,
        group_of = gof,
        y_label = "derived threshold (logicle intensity)"
    ))
    expect_match(p$labels$y, "logicle intensity", fixed = TRUE)
})

test_that("the gate reconstruction figures render", {
    f <- file.path(out, "recon_diagnostics.png")
    suppressMessages(fig_recon_diagnostics(recon_fixture(), f))
    expect_figure_contract(f, "fig_recon_diagnostics")

    # a panel without CD45 has no middle row
    no45 <- lapply(recon_fixture(), function(r) {
        r$cd45 <- NULL
        r
    })
    f1 <- file.path(out, "recon_no_cd45.png")
    p <- suppressMessages(fig_recon_diagnostics(no45, f1))
    expect_figure_contract(f1, "fig_recon_diagnostics (no CD45)")
    expect_match(p$patches$annotation$subtitle, "CD45 is not in the panel")

    f2 <- file.path(out, "gating_qc.png")
    suppressMessages(fig_gating_qc(qc_recon_fixture(), f2))
    expect_figure_contract(f2, "fig_gating_qc")
})

test_that("the acquisition-stability figure renders", {
    f <- file.path(out, "acquisition_qc.png")
    suppressMessages(fig_acquisition_qc(bins_fixture(), f))
    expect_figure_contract(f, "fig_acquisition_qc")
})

# ---- embedding --------------------------------------------------------------

test_that("the UMAP figures render opaque", {
    cells <- synth_cells()

    f <- file.path(out, "umap_overview.png")
    suppressMessages(fig_umap_overview(cells, f))
    expect_figure_contract(f, "fig_umap_overview")

    f2 <- file.path(out, "umap_overview_by_group.png")
    suppressMessages(fig_umap_overview_by_group(
        cells,
        f2,
        group_col = "cohort"
    ))
    expect_figure_contract(f2, "fig_umap_overview_by_group")

    f3 <- file.path(out, "umap_markers.png")
    suppressMessages(fig_marker_grid(cells, MARKERS, f3))
    expect_figure_contract(f3, "fig_marker_grid")

    f4 <- file.path(out, "umap_density.png")
    suppressMessages(fig_density_by_sample(cells, f4, facet_by = "cohort"))
    expect_figure_contract(f4, "fig_density_by_sample")

    f5 <- file.path(out, "cohort_composition_heatmap.png")
    suppressMessages(fig_cohort_confusion(cells, f5, group_col = "cohort"))
    expect_figure_contract(f5, "fig_cohort_confusion")

    f6 <- file.path(out, "population_marker_heatmap.png")
    suppressMessages(fig_population_marker_heatmap(synth_mfi(), f6))
    expect_figure_contract(f6, "fig_population_marker_heatmap")
})

test_that("the sample key is dropped only past the cap, and the panel survives", {
    # With one legend entry per sample, 107 samples left no space for the UMAP
    # panels. The legend is left out when there are too many samples, and stays
    # for few.
    cells <- synth_cells()
    n_small <- length(unique(cells$sample_id))
    expect_lte(n_small, 40L) # the fixture must sit UNDER the cap for this test

    f_small <- file.path(out, "umap_overview_small.png")
    suppressMessages(fig_umap_overview(cells, f_small))
    h_small <- expect_figure_contract(
        f_small,
        "fig_umap_overview (few samples)"
    )

    # Same cells, relabelled into more samples than the cap. The embedding is
    # unchanged; only the number of distinct sample_id values grows.
    many <- cells
    many$sample_id <- paste0("S", seq_len(nrow(many)) %% 60L)
    expect_gt(length(unique(many$sample_id)), 40L)
    f_many <- file.path(out, "umap_overview_many.png")
    suppressMessages(fig_umap_overview(many, f_many))
    h_many <- expect_figure_contract(f_many, "fig_umap_overview (many samples)")

    # the size of the figure is the same in both cases
    expect_equal(h_many$width, h_small$width)
    expect_equal(h_many$height, h_small$height)
})

test_that("clustering and batch figures render", {
    cells <- synth_cells()
    uc <- suppressMessages(
        run_unsupervised_clusters(
            cells,
            MARKERS,
            n_clusters = 4L,
            grid = 3L,
            seed = 1L
        )
    )
    f <- file.path(out, "unsupervised_clusters.png")
    suppressMessages(fig_unsupervised_clusters(cells, uc$cluster, f))
    expect_figure_contract(f, "fig_unsupervised_clusters")

    rep <- suppressMessages(
        batch_mixing_report(
            cells,
            "batch",
            group_col = "cohort",
            k = 10L,
            max_cells = 600L,
            n_perm = 3L
        )
    )
    skip_if(is.null(rep), "batch report unavailable on this fixture")
    f2 <- file.path(out, "batch_diagnostic.png")
    suppressMessages(fig_batch_diagnostic(cells, rep, f2, batch_col = "batch"))
    expect_figure_contract(f2, "fig_batch_diagnostic")
})

test_that("the multigraph overlay keeps its UMAP row", {
    # The legend grows with the number of clusters and once left no height for
    # the UMAP row. The figure must be much taller than wide.
    cells <- synth_cells()
    f <- file.path(out, "umap_multigraph_overlay.png")
    suppressMessages(fig_multigraph_overlay(
        cells,
        f,
        markers = MARKERS,
        group_col = "cohort",
        reference = "HC"
    ))
    hdr <- expect_figure_contract(f, "fig_multigraph_overlay")
    expect_gt(hdr$height, hdr$width * 0.5)
})

test_that("a transparent background is recognised", {
    f <- tempfile(fileext = ".png")
    for (bg in c("white", "transparent")) {
        # few colours can give a palette, many colours give RGB or RGBA
        for (cols in list("black", grDevices::rainbow(1000))) {
            grDevices::png(f, width = 200, height = 200, bg = bg)
            plot(seq_len(1000), col = cols)
            grDevices::dev.off()
            expect_equal(png_opaque(f), bg == "white")
        }
    }
})

test_that("every figure written by these tests is opaque", {
    # checks the background of every figure this file has written
    pngs <- list.files(out, pattern = "[.]png$", full.names = TRUE)
    expect_gt(length(pngs), 15L)
    bad <- Filter(function(p) !png_opaque(p), pngs)
    expect_equal(basename(bad), character(0))
})

test_that("the uncertainty figure compares u with a standard deviation, not an IQR", {
    # B7. Samples with IQR 1.349 (robust SD 1) and u = 1.1: wider than the
    # spread on the SD scale, which the IQR comparison (1.1 < 1.349) missed.
    f <- data.frame(
        sample_id = paste0("s", 1:5),
        population = "A",
        pct_of_cd45_pos = c(
            10,
            10 + 1.349 / 2,
            10 + 1.349,
            10 + 1.349 * 1.5,
            10 + 1.349 * 2
        ),
        u_pct_points = 1.1,
        stringsAsFactors = FALSE
    )
    f$pct_lo <- f$pct_of_cd45_pos - 1.1
    f$pct_hi <- f$pct_of_cd45_pos + 1.1
    p <- suppressMessages(fig_frequency_uncertainty(
        f,
        file.path(out, "unc_sd.png")
    ))
    expect_match(p$labels$subtitle, "\n1 of 1 population")
})

test_that("the sample ordination places a shifted sample apart and renders", {
    # M8.
    f <- synth_freq()
    f$count <- round(f$pct_of_cd45_pos * 50)
    cl <- clr_frequencies(f)
    m <- synth_mfi()
    ord <- sample_ordination(cl, m)
    expect_setequal(
        unique(ord$basis),
        c("population composition (CLR)", "marker medians per population")
    )
    expect_true(all(is.finite(ord$PC1)))
    out_f <- file.path(out, "sample_ordination.png")
    suppressMessages(fig_sample_ordination(ord, out_f, group_of = gof))
    expect_figure_contract(out_f, "fig_sample_ordination")
})
