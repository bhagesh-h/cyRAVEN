# =============================================================================
# Batch diagnostics, LISI, figures, and package state
# =============================================================================

test_that("LISI stays within its definitional bounds", {
    cells <- synth_cells()
    co <- as.matrix(cells[, c("umap_1", "umap_2")])
    s <- lisi_score(co, cells$batch, k = 20L)
    # 1 = every neighbour shares the cell's batch; the number of batches = fully
    # mixed. Anything outside that range is a bug, not a finding.
    expect_true(all(s >= 1 - 1e-9))
    expect_true(all(s <= length(unique(cells$batch)) + 1e-9))
})

test_that("partial neighbour selection picks the same set as a full sort", {
    # lisi_score() selects the k nearest with a partial sort. The Simpson index
    # needs only the set, which must be the same as after a full sort, with
    # ties.
    withr::local_seed(8)
    for (trial in 1:20) {
        dr <- c(stats::rnorm(200), rep(0.5, 5)) # deliberate ties
        k <- 10L
        slow <- sort(order(dr)[seq_len(k)])
        kth <- sort.int(dr, partial = k)[k]
        nb <- which(dr <= kth)
        if (length(nb) > k) {
            nb <- nb[order(dr[nb])[seq_len(k)]]
        }
        expect_identical(sort(nb), slow)
    }
})

test_that("batch report detects total batch/cohort confounding", {
    cells <- synth_cells() # batch is perfectly nested in cohort
    br <- suppressMessages(
        batch_mixing_report(
            cells,
            "batch",
            group_col = "cohort",
            k = 20L,
            n_perm = 8L
        )
    )
    expect_false(is.null(br))
    expect_identical(nrow(br$summary), 1L)
    expect_gte(br$confounding$cramers_v, 0.8)
    expect_match(br$confounding$verdict, "^SEVERE")
})

test_that("batch report restores the RNG stream", {
    cells <- synth_cells()
    set.seed(31)
    before <- stats::runif(3)
    set.seed(31)
    invisible(suppressMessages(
        batch_mixing_report(cells, "batch", k = 10L, n_perm = 3L)
    ))
    expect_identical(before, stats::runif(3))
})

test_that("a single batch level yields no figure", {
    cells <- synth_cells()
    cells$batch <- "only"
    expect_null(suppressMessages(batch_mixing_report(cells, "batch")))
})

test_that("plot text wraps to the figure width and preserves hard breaks", {
    long <- paste(rep("word", 60), collapse = " ")
    w <- wrap_plot_text(long, width_in = 6)
    expect_gt(length(strsplit(w, "\n")[[1]]), 1L)
    # Explicit newlines in captions are intentional and must survive wrapping.
    two <- wrap_plot_text("short one\nshort two", width_in = 12)
    expect_identical(two, "short one\nshort two")
})

test_that("tile text colour is chosen by contrast, not by a fixed threshold", {
    # Dark fills must take white ink, light fills dark ink. Comparing WCAG
    # contrast ratios keeps this correct if the palette is re-themed.
    cols <- contrast_text_colour(
        c(0, 50, 100),
        limits = c(0, 100),
        option = "D"
    )
    expect_length(cols, 3L)
    expect_identical(cols[1], "white") # viridis "D" is near-black at 0
    expect_true(cols[3] != "white") # and bright yellow at 100
})

test_that("expected_positive_markers reads the spec it audits", {
    e <- expected_positive_markers(default_population_spec())
    expect_setequal(e[["CD3 pos CD4 pos"]], c("CD3", "CD4"))
    # "intermediate" is not "above": a population defined by an intermediate
    # band has no required-positive marker and must not be outlined as if it
    # did.
    expect_false("CD14 int CD16 int" %in% names(e))
})

test_that("figures are written and are not blank", {
    od <- withr::local_tempdir()
    mfi <- synth_mfi()
    cells <- synth_cells()

    f1 <- file.path(od, "heat.png")
    suppressMessages(fig_population_marker_heatmap(
        mfi,
        f1,
        annotate_expected = expected_positive_markers(default_population_spec())
    ))
    expect_true(file.exists(f1))
    expect_gt(file.size(f1), 5000)

    f2 <- file.path(od, "conf.png")
    d <- suppressMessages(fig_cohort_confusion(cells, f2, group_col = "cohort"))
    expect_true(file.exists(f2))
    expect_gt(file.size(f2), 5000)
    # Each population's cohort shares are a composition and must close to 100%.
    expect_true(all(abs(tapply(d$pct, d$population, sum) - 100) < 1e-6))
})

test_that("the run manifest records what produced a result set", {
    p <- file.path(withr::local_tempdir(), "manifest.txt")
    write_run_manifest(
        p,
        opt = list(outdir = ".", seed = 42),
        files = character(0),
        status = "completed"
    )
    x <- readLines(p)
    expect_true(any(grepl("^status: completed", x)))
    expect_true(any(grepl("^r_version:", x)))
    expect_true(any(grepl("ggplot2:", x)))
    expect_true(any(grepl("sessionInfo", x)))
})

test_that("package state is settable and restorable", {
    old <- set_fcs_colors(list(gate_highlight = "#0072F0"))
    expect_identical(fcs_colors()$gate_highlight, "#0072F0")
    # A partial override must not blank the keys it omits.
    expect_false(is.null(fcs_colors()$population_palette))
    set_fcs_colors(old)

    oldg <- set_reference_group("HC")
    expect_identical(reference_group(), "HC")
    set_reference_group(oldg)
})

test_that("verbosity is controlled by an option, not by an argument", {
    withr::local_options(cyRAVEN.verbose = "none")
    expect_silent(log_msg("this must not appear"))
    withr::local_options(cyRAVEN.verbose = "inform")
    expect_message(log_msg("this must appear"), "must appear")
})

test_that("batch confounding is reported for every design variable, not only the study group", {
    # Each batch falls on one visit, so batch overlaps with the timepoint and
    # not with the study group. The group column alone would give "low".
    set.seed(1)
    n <- 600
    tp <- rep(c("d0", "d3", "d7"), each = n / 3)
    cells <- data.frame(
        umap_1 = stats::rnorm(n),
        umap_2 = stats::rnorm(n),
        sample_id = paste0("S", rep(seq_len(12), each = n / 12)),
        batch = ifelse(tp == "d0", "B1", ifelse(tp == "d3", "B2", "B3")),
        timepoint = tp,
        grp = rep(c("A", "B"), length.out = n),
        stringsAsFactors = FALSE
    )

    br <- batch_mixing_report(
        cells,
        "batch",
        group_col = c("grp", "timepoint"),
        n_perm = 3L,
        max_cells = 300L
    )
    expect_false(is.null(br$confounding))
    expect_setequal(br$confounding$group_column, c("grp", "timepoint"))
    # Worst first, so the caption and the log quote the variable that matters.
    expect_identical(br$confounding$group_column[1], "timepoint")
    v <- stats::setNames(br$confounding$cramers_v, br$confounding$group_column)
    expect_gt(v[["timepoint"]], 0.9) # batch IS the timepoint here
    expect_lt(v[["grp"]], 0.3)
})

test_that("a single group column still yields a one-row confounding table", {
    set.seed(2)
    n <- 300
    cells <- data.frame(
        umap_1 = stats::rnorm(n),
        umap_2 = stats::rnorm(n),
        sample_id = paste0("S", rep(seq_len(6), each = n / 6)),
        batch = rep(c("B1", "B2"), length.out = n),
        grp = rep(c("A", "B"), each = n / 2),
        stringsAsFactors = FALSE
    )
    br <- batch_mixing_report(
        cells,
        "batch",
        group_col = "grp",
        n_perm = 3L,
        max_cells = 200L
    )
    expect_identical(nrow(br$confounding), 1L)
    expect_identical(br$confounding$group_column, "grp")
})

test_that("the batch diagnostic's Cramer's V and verdict match the refusal's", {
    # Same V as cramers_v() (no continuity correction) and the verdict scaled by
    # table size, so a 3 x 3 association that correct_batch() refuses is not
    # called moderate here.
    mk_cells <- function(tab) {
        b <- rep(rownames(tab), rowSums(tab))
        g <- unlist(lapply(seq_len(nrow(tab)), function(i) {
            rep(colnames(tab), tab[i, ])
        }))
        data.frame(
            umap_1 = seq_along(b),
            umap_2 = 0,
            batch = b,
            cohort = g,
            stringsAsFactors = FALSE
        )
    }
    t2 <- matrix(
        c(70, 30, 30, 70),
        2,
        dimnames = list(c("b1", "b2"), c("x", "y"))
    )
    r2 <- suppressMessages(batch_mixing_report(
        mk_cells(t2),
        "batch",
        n_perm = 2L
    ))
    expect_equal(r2$confounding$cramers_v, 0.4)
    expect_match(r2$confounding$verdict, "^moderate")
    t3 <- matrix(
        c(60, 20, 20, 20, 60, 20, 20, 20, 60),
        3,
        dimnames = list(c("b1", "b2", "b3"), c("x", "y", "z"))
    )
    r3 <- suppressMessages(batch_mixing_report(
        mk_cells(t3),
        "batch",
        n_perm = 2L
    ))
    expect_equal(r3$confounding$cramers_v, 0.4)
    expect_match(r3$confounding$verdict, "^substantial")
    expect_gt(0.4, cramers_v_limit(mk_cells(t3)$batch, mk_cells(t3)$cohort))
})

test_that("LISI from neighbours found once equals the one-pass computation", {
    # S3. The permutation null reuses the neighbour matrix; the result must be
    # the same as recomputing the neighbours for each label vector.
    withr::local_seed(4)
    co <- matrix(stats::rnorm(1200), ncol = 2)
    lab <- sample(c("A", "B", "C"), 600, replace = TRUE)
    nbm <- lisi_neighbours(co, 15L)
    ref <- vapply(
        seq_len(600),
        function(i) {
            d <- sqrt(colSums((t(co) - co[i, ])^2))
            d[i] <- Inf
            p <- table(factor(lab[order(d)[1:15]], levels = c("A", "B", "C"))) /
                15
            1 / sum(p^2)
        },
        numeric(1)
    )
    expect_equal(lisi_from_neighbours(nbm, lab), ref)
    perm <- sample(lab)
    expect_equal(lisi_from_neighbours(nbm, perm), lisi_score(co, perm, 15L))
})

test_that("a rerun removes only the files the previous run wrote and it did not", {
    d <- file.path(tempfile(), "results")
    dir.create(file.path(d, "sub"), recursive = TRUE)
    t0 <- Sys.time() - 10
    for (f in c("a.csv", "refused.csv", "sub/x.fcs")) {
        writeLines("1", file.path(d, f))
    }
    writeLines("mine", file.path(d, "notes.txt")) # never listed by a run
    Sys.setFileTime(
        file.path(d, c("a.csv", "refused.csv", "sub/x.fcs", "notes.txt")),
        t0
    )
    writeLines(
        c("# list", "a.csv", "refused.csv", "sub/x.fcs", "../outside.txt"),
        file.path(d, "run_outputs.txt")
    )
    prev <- read_run_outputs(d)
    expect_setequal(
        prev,
        c("a.csv", "refused.csv", "sub/x.fcs", "../outside.txt")
    )
    started <- Sys.time()
    writeLines("2", file.path(d, "a.csv")) # written again by this run
    writeLines("2", file.path(d, "new.csv"))
    # a failed run removes nothing and carries the old entries forward
    expect_length(tidy_run_outputs(d, started, prev, completed = FALSE), 0)
    expect_true(file.exists(file.path(d, "refused.csv")))
    expect_true(all(
        c("refused.csv", "sub/x.fcs", "new.csv") %in% read_run_outputs(d)
    ))
    # a completed run removes them, and the empty folder they leave
    rm <- tidy_run_outputs(d, started, read_run_outputs(d), completed = TRUE)
    expect_setequal(rm, c("refused.csv", "sub/x.fcs"))
    expect_false(dir.exists(file.path(d, "sub")))
    expect_true(file.exists(file.path(d, "a.csv")))
    expect_true(file.exists(file.path(d, "notes.txt")))
    expect_setequal(read_run_outputs(d), c("a.csv", "new.csv"))
})
