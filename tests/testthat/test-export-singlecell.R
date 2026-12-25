# Two files on the same detectors; `extra` adds a marker the other lacks.
sc_file <- function(path, n, seed, extra = FALSE) {
    withr::local_seed(seed)
    ex <- cbind(
        `FSC-A` = round(stats::runif(n, 5e4, 2e5)),
        `FSC-H` = round(stats::runif(n, 5e4, 2e5)),
        `SSC-A` = round(stats::runif(n, 1e4, 9e4)),
        `FITC-A` = round(stats::rlnorm(n, 7, 1)),
        `PE-A` = round(stats::rlnorm(n, 7, 1))
    )
    desc <- c(NA, NA, NA, "CD45", "CD3")
    if (extra) {
        ex <- cbind(ex, `APC-A` = round(stats::rlnorm(n, 7, 1)))
        desc <- c(desc, "CD16")
    }
    ff <- flowCore::flowFrame(ex)
    p <- flowCore::pData(flowCore::parameters(ff))
    p$desc <- desc
    p$range <- 262144
    p$maxRange <- 262143
    flowCore::pData(flowCore::parameters(ff)) <- p
    flowCore::keyword(ff)[["$SPILLOVER"]] <-
        matrix(
            c(1, 0.2, 0, 1),
            2,
            byrow = TRUE,
            dimnames = list(NULL, c("FITC-A", "PE-A"))
        )
    suppressWarnings(flowCore::write.FCS(ff, path))
    path
}
sc_state <- function(d) {
    tr <- cyRAVEN:::make_transform("arcsinh", cofactor = 150)
    ids <- c("S 1", "S2")
    f <- c(
        sc_file(file.path(d, "one.fcs"), 500, 1, extra = TRUE),
        sc_file(file.path(d, "two.fcs"), 400, 2)
    )
    reads <- gates <- pops <- list()
    for (i in 1:2) {
        rd <- suppressMessages(read_fcs_resolved(f[i], sample_id = ids[i]))
        rd$path <- f[i]
        x <- suppressMessages(cyRAVEN:::maybe_compensate(rd$exprs, rd$keywords))
        rd$compensation <- attr(x, "compensation")
        attr(x, "compensation") <- attr(x, "spillover") <- NULL
        cd45 <- x[, "FITC.A"] > 800
        t3 <- cd45 & x[, "PE.A"] > 1200
        tmat <- cbind(CD3 = tr$fn(x[, "PE.A"], "CD3"))
        rd$exprs <- NULL
        rd$true <- x # the run has dropped these by then
        reads[[ids[i]]] <- rd
        gates[[ids[i]]] <- list(masks = list(cd45_pos = cd45))
        pops[[ids[i]]] <- list(
            tmat = tmat,
            scored = list(
                masks = list(`CD3 T cells` = t3),
                labels = ifelse(t3, "CD3 T cells", "Other CD45+")
            )
        )
    }
    list(
        reads = reads,
        gates = gates,
        pops = pops,
        tr = list(panel_1 = tr),
        panel = stats::setNames(c("panel_1", "panel_1"), ids),
        spec = list(`CD3 T cells` = list(CD3 = "above")),
        blocks = list(x = list(markers = c("CD3", "CD45"))),
        samples = data.frame(
            sample_id = ids,
            condition = c("a", "b"),
            patient_id = c("p1", "p2")
        ),
        umap = list(
            panel_1 = data.frame(
                sample_id = "S2",
                file_event = reads[[2]]$file_event[which(
                    gates[[2]]$masks$cd45_pos
                )[1:5]],
                umap_1 = 1:5,
                umap_2 = 6:10
            )
        )
    )
}
sc_run <- function(s, o, ...) {
    suppressMessages(export_single_cell(
        s$reads,
        s$gates,
        s$pops,
        s$tr,
        s$panel,
        o,
        spec = s$spec,
        blocks = s$blocks,
        samples = s$samples,
        umap = s$umap,
        ...
    ))
}

test_that("the CATALYST files hold compensated values of the shared markers", {
    d <- withr::local_tempdir()
    s <- sc_state(d)
    sc_run(s, d)
    o <- file.path(d, "catalyst", "panel_1")
    p <- utils::read.csv(file.path(o, "panel.csv"))
    m <- utils::read.csv(file.path(o, "md.csv"))
    expect_identical(p$antigen, c("CD45", "CD3")) # CD16 is in one file only
    expect_identical(p$fcs_colname, c("FITC-A", "PE-A"))
    # CD3 defines a population
    expect_identical(p$marker_class, c("state", "type"))
    expect_identical(p$cofactor, c(150L, 150L))
    expect_identical(m$file_name, c("S_1.fcs", "S2.fcs"))
    expect_true(all(c("sample_id", "condition", "patient_id") %in% names(m)))
    for (i in 1:2) {
        ff <- flowCore::read.FCS(
            file.path(o, "fcs", m$file_name[i]),
            transformation = FALSE,
            truncate_max_range = FALSE
        )
        expect_identical(unname(flowCore::colnames(ff)), p$fcs_colname)
        k <- s$gates[[i]]$masks$cd45_pos
        expect_equal(
            unname(flowCore::exprs(ff)[,]),
            unname(s$reads[[i]]$true[k, c("FITC.A", "PE.A")]),
            tolerance = 1e-6
        )
        expect_false(any(
            c("$SPILLOVER", "SPILL") %in% names(flowCore::keyword(ff))
        ))
    }
})

test_that("the Spectre files read as one data set and carry the labels", {
    d <- withr::local_tempdir()
    s <- sc_state(d)
    sc_run(s, d, catalyst = FALSE, spectre = TRUE)
    expect_false(dir.exists(file.path(d, "catalyst")))
    o <- file.path(d, "spectre", "panel_1")
    # Spectre reads every .csv of one folder, so the sample table is outside it
    expect_setequal(list.files(file.path(o, "data")), c("S_1.csv", "S2.csv"))
    x <- data.table::fread(file.path(o, "data", "S_1.csv"), data.table = FALSE)
    y <- data.table::fread(file.path(o, "data", "S2.csv"), data.table = FALSE)
    expect_identical(names(x), names(y))
    expect_true(all(
        c("PE-A_CD3", "PE-A_CD3_asinh", "APC-A_CD16") %in% names(x)
    ))
    expect_true(all(is.na(y[["APC-A_CD16"]])))
    expect_equal(
        x[["PE-A_CD3_asinh"]],
        asinh(x[["PE-A_CD3"]] / 150),
        tolerance = 1e-5
    )
    expect_identical(
        sum(x[["pop_CD3 T cells"]]),
        sum(s$pops[[1]]$scored$masks[[1]])
    )
    expect_identical(sum(is.finite(y$UMAP_X)), 5L)
    t <- utils::read.csv(file.path(o, "sample_table.csv"))
    expect_identical(t$FileName, c("S_1", "S2")) # as read.files() names them
    expect_identical(t$Cells, c(nrow(x), nrow(y)))
})

test_that("one channel spelt two ways is one channel; two dyes are said", {
    cc <- cyRAVEN:::common_channel
    expect_identical(
        as.character(cc(c("[[RB613]]-A", "RB613-A"), "CD56")),
        "RB613-A"
    )
    expect_false(attr(cc(c("[[RB613]]-A", "RB613-A"), "CD56"), "mixed"))
    expect_identical(as.character(cc(c("PE-A", "APC-A"), "CD56")), "CD56")

    # the second file carries CD3 and CD45 on each other's detectors
    d <- withr::local_tempdir()
    s <- sc_state(d)
    mk <- s$reads[[2]]$marker_cols
    mk[c("CD45", "CD3")] <- mk[c("CD3", "CD45")]
    s$reads[[2]]$marker_cols <- mk
    out <- utils::capture.output(
        m <- utils::capture.output(
            export_single_cell(
                s$reads,
                s$gates,
                s$pops,
                s$tr,
                s$panel,
                d,
                spectre = TRUE,
                spec = s$spec,
                samples = s$samples
            ),
            type = "message"
        )
    )
    expect_match(
        paste(c(out, m), collapse = " "),
        "CD45, CD3 measured on different channels"
    )
    o <- file.path(d, "catalyst", "panel_1")
    p <- utils::read.csv(file.path(o, "panel.csv"))
    expect_identical(p$fcs_colname, c("CD45", "CD3"))
    ff <- flowCore::read.FCS(
        file.path(o, "fcs", "S2.fcs"),
        transformation = FALSE,
        truncate_max_range = FALSE
    )
    k <- s$gates[[2]]$masks$cd45_pos
    expect_equal(
        unname(flowCore::exprs(ff)[, "CD3"]),
        unname(s$reads[[2]]$true[k, "FITC.A"]),
        tolerance = 1e-6
    )
    y <- data.table::fread(
        file.path(d, "spectre", "panel_1", "data", "S2.csv"),
        data.table = FALSE
    )
    expect_true(all(c("CD3", "CD3_asinh") %in% names(y)))
})

test_that("the SingleCellExperiment has the layout CATALYST reads", {
    skip_if_not_installed("SingleCellExperiment")
    d <- withr::local_tempdir()
    s <- sc_state(d)
    s$samples$condition <- factor(s$samples$condition, levels = c("b", "a"))
    sc_run(s, d)
    sce <- readRDS(file.path(d, "catalyst", "panel_1", "cyraven_sce.rds"))
    cd <- SummarizedExperiment::colData(sce)
    md <- S4Vectors::metadata(sce)
    expect_identical(
        SummarizedExperiment::assayNames(sce),
        c("counts", "exprs")
    )
    expect_identical(levels(cd$condition), c("b", "a"))
    expect_equal(
        SummarizedExperiment::assay(sce, "exprs")["CD3", ],
        asinh(SummarizedExperiment::assay(sce, "counts")["CD3", ] / 150),
        tolerance = 1e-5
    )
    expect_identical(
        md$experiment_info$n_cells,
        unname(vapply(s$gates, function(g) sum(g$masks$cd45_pos), 0L))
    )
    lab <- md$cluster_codes$population[match(
        cd$cluster_id,
        md$cluster_codes[, 1]
    )]
    expect_identical(
        as.character(lab),
        unlist(lapply(1:2, function(i) {
            s$pops[[i]]$scored$labels[s$gates[[i]]$masks$cd45_pos]
        }))
    )
    expect_identical(as.character(cd$population), as.character(lab))
    expect_identical(
        unname(SingleCellExperiment::int_metadata(sce)$cofactor),
        c(150, 150)
    )
    expect_identical(
        names(SingleCellExperiment::int_metadata(sce)$cofactor),
        c("FITC-A", "PE-A")
    )
    expect_identical(
        sum(is.finite(SingleCellExperiment::reducedDim(sce, "UMAP")[, 1])),
        5L
    )
})

test_that("no cofactor is stored under another transform", {
    skip_if_not_installed("SingleCellExperiment")
    mk <- data.frame(
        fcs_colname = "PE-A",
        antigen = "CD3",
        marker_class = "type",
        cofactor = NA_real_
    )
    sce <- as_sce(
        t(1:3),
        t(1:3 / 10),
        data.frame(
            sample_id = c("a", "a", "b"),
            population = c("x", "y", "x"),
            file_event = 1:3
        ),
        mk,
        data.frame(sample_id = c("a", "b"), condition = "c")
    )
    expect_null(SingleCellExperiment::int_metadata(sce)$cofactor)
    expect_error(
        as_sce(
            t(1:3),
            t(1:2),
            data.frame(sample_id = "a"),
            mk,
            data.frame(sample_id = "a")
        ),
        "do not describe the same data"
    )
})

test_that("the cyCONDOR object has one row per cell in every table", {
    d <- withr::local_tempdir()
    s <- sc_state(d)
    s$samples$condition <- factor(s$samples$condition, levels = c("b", "a"))
    sc_run(s, d, catalyst = FALSE, cycondor = TRUE)
    expect_false(dir.exists(file.path(d, "catalyst")))
    x <- readRDS(file.path(d, "cycondor", "panel_1", "cyraven_fcd.rds"))
    expect_s3_class(x, "flow_cytometry_dataframe")
    # CD16 is in one file only
    expect_identical(names(x$expr$orig), c("CD45", "CD3"))
    an <- x$anno$cell_anno
    expect_true(all(vapply(
        unlist(unclass(x)[c("expr", "anno", "clustering")], recursive = FALSE),
        function(t) identical(rownames(t), rownames(an)),
        logical(1)
    )))
    expect_identical(anyDuplicated(rownames(an)), 0L)
    expect_identical(levels(an$condition), c("b", "a"))
    expect_identical(levels(an$expfcs_filename), c("one.fcs", "two.fcs"))
    for (i in 1:2) {
        k <- s$gates[[i]]$masks$cd45_pos
        at <- an$sample_id == names(s$gates)[i]
        expect_identical(
            an$file_event[at],
            as.integer(s$reads[[i]]$file_event[k])
        )
        expect_equal(
            x$expr$orig$CD3[at],
            unname(s$pops[[i]]$tmat[k, "CD3"]),
            tolerance = 1e-5
        )
        expect_identical(
            as.character(x$clustering$cyRAVEN$metaclusters[at]),
            s$pops[[i]]$scored$labels[k]
        )
    }
    # five cells were embedded: no umap table, coordinates beside the sample
    # variables
    expect_null(x[["umap"]])
    expect_identical(sum(is.finite(an$umap_1)), 5L)
})

test_that("the cyCONDOR object carries the UMAP when every cell has coordinates", {
    cells <- data.frame(
        sample_id = c("a", "a", "b"),
        population = c("x", "y", "x"),
        file_event = c(1, 4, 1),
        umap_1 = 1:3,
        umap_2 = 4:6
    )
    v <- matrix(1:6 / 10, 2, dimnames = list(c("CD3", "HLA-DR"), NULL))
    x <- as_fcd(
        v,
        cells,
        data.frame(sample_id = c("a", "b"), condition = "c"),
        "logicle"
    )
    expect_identical(colnames(x$umap$cyRAVEN), c("UMAP1", "UMAP2"))
    expect_identical(rownames(x$umap$cyRAVEN), rownames(x$expr$orig))
    expect_null(x$anno$cell_anno$umap_1)
    expect_identical(names(x$expr$orig), c("CD3", "HLA-DR"))
    expect_equal(x$expr$orig[["HLA-DR"]], c(0.2, 0.4, 0.6))
    expect_identical(
        as.character(x$anno$cell_anno$expfcs_filename),
        c("a", "a", "b")
    )
    expect_error(
        as_fcd(v, cells[c(1, 1, 3), ], data.frame(sample_id = c("a", "b"))),
        "twice"
    )
    expect_error(
        as_fcd(v, cells, data.frame(sample_id = "a")),
        "missing from `samples`"
    )
})

test_that("all three outputs come from one pass", {
    d <- withr::local_tempdir()
    s <- sc_state(d)
    r <- sc_run(s, d, spectre = TRUE, cycondor = TRUE)
    expect_setequal(r$output, c("catalyst", "spectre", "cycondor"))
    expect_identical(length(unique(r$cells)), 1L)
    expect_false(
        "expfcs_filename" %in%
            names(utils::read.csv(file.path(
                d,
                "spectre",
                "panel_1",
                "sample_table.csv"
            )))
    )
})
