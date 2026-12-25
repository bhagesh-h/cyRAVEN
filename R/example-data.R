# =============================================================================
# A small simulated cohort for the examples and the vignette
#
# Almost every function works on gated samples, so an example needs some. The
# cohort is simulated, not taken from a study: the differences between its two
# groups are put in, so the output of an example can be checked against what is
# known to be there. It is no evidence of how well a method works on real data.
# =============================================================================

# The cell types: share of the CD45+ cells in controls and patients, relative
# size and granularity, and the markers they carry.
sim_cell_types <- function() {
    list(
        "CD4 T cells" = list(
            share = c(0.34, 0.20),
            fsc = 1.0,
            ssc = 1.0,
            pos = c("CD3", "CD4")
        ),
        "CD8 T cells" = list(
            share = c(0.20, 0.23),
            fsc = 1.0,
            ssc = 1.0,
            pos = c("CD3", "CD8")
        ),
        "B cells" = list(
            share = c(0.13, 0.15),
            fsc = 1.0,
            ssc = 0.95,
            pos = "CD19"
        ),
        "Monocytes" = list(
            share = c(0.23, 0.30),
            fsc = 1.4,
            ssc = 1.9,
            pos = "CD14"
        ),
        "other" = list(
            share = c(0.10, 0.12),
            fsc = 1.0,
            ssc = 1.05,
            pos = character(0)
        )
    )
}

# One file's events, in linear units. `patient` moves the shares and raises CD38
# on CD8 T cells; `day2` multiplies the fluorescence by 1.25. Draws from the
# caller's random stream.
sim_events <- function(n, patient = FALSE, day2 = FALSE) {
    ty <- sim_cell_types()
    markers <- c("CD3", "CD4", "CD8", "CD19", "CD14", "CD38")
    share <- vapply(ty, function(t) t$share[1L + patient], numeric(1))
    share <- share * exp(stats::rnorm(length(share), 0, 0.08))
    k <- sample(names(ty), n, TRUE, share)
    neg <- function(m) stats::rnorm(m, 0, 60)
    pos <- function(m, centre) centre * exp(stats::rnorm(m, 0, 0.35))
    fsc <- 90000 * vapply(ty, `[[`, 1, "fsc")[k] * exp(stats::rnorm(n, 0, 0.09))
    ssc <- 30000 * vapply(ty, `[[`, 1, "ssc")[k] * exp(stats::rnorm(n, 0, 0.14))
    x <- matrix(neg(n * 6L), n, 6L, dimnames = list(NULL, markers))
    for (t in names(ty)) {
        for (m in ty[[t]]$pos) {
            i <- which(k == t)
            x[i, m] <- pos(length(i), 5000)
        }
    }
    # CD38: on 25% of the CD8 T cells in controls and on 60% in patients
    i <- which(
        k == "CD8 T cells" & stats::runif(n) < (if (patient) 0.6 else 0.25)
    )
    x[i, "CD38"] <- pos(length(i), 3000)
    cd45 <- pos(n, 9000)
    via <- neg(n)
    u <- stats::runif(n)
    dead <- u < 0.06
    via[dead] <- pos(sum(dead), 6000)
    red <- u > 0.95
    cd45[red] <- neg(sum(red))
    x[red, ] <- neg(sum(red) * 6L)
    deb <- u > 0.90 & !red
    fsc[deb] <- fsc[deb] * 0.2
    ssc[deb] <- ssc[deb] * 0.3
    cd45[deb] <- neg(sum(deb))
    x[deb, ] <- neg(sum(deb) * 6L)
    dbl <- u > 0.87 & u <= 0.90
    h <- fsc * 0.85 * exp(stats::rnorm(n, 0, 0.02))
    fsc[dbl] <- fsc[dbl] * 1.9
    gain <- if (day2) 1.25 else 1
    cbind(
        "FSC-A" = fsc,
        "FSC-H" = h,
        "SSC-A" = ssc,
        Viability = via * gain,
        CD45 = cd45 * gain,
        x * gain,
        Time = sort(stats::runif(n, 0, 60))
    )
}

#' A small simulated cohort
#'
#' @description
#' `simulate_cohort()` writes a small simulated study as FCS files, with its
#' sample sheet and configuration, in the form [run_cyraven()] reads.
#' `example_cohort()` also reads and gates these files and returns the result of
#' each step. The help pages and the vignette use it.
#'
#' @details
#' Half of the donors are controls and half are patients, and each half was
#' measured on two days. Known differences are put in:
#'
#' * CD4 T cells are 34% of the CD45+ cells in controls and 20% in patients,
#'   before a variation of about 8% between donors.
#' * 25% of the CD8 T cells carry CD38 in controls, 60% in patients.
#' * Fluorescence is 1.25 times brighter on the second day.
#'
#' The files also hold dead cells, doublets, debris and CD45-negative events.
#' The data are drawn from simple distributions. They show how the functions are
#' used, not how well they work on real samples; for real public data see
#' [write_demo_cohort()].
#'
#' Random numbers come from the current stream, so call [set.seed()] first for
#' the same data every time.
#'
#' @param dir folder to write into; created if absent.
#' @param n_donors number of donors, one file each. Default `8L`.
#' @param n_cells events per file. Default `2000L`.
#' @return `simulate_cohort()`: invisibly, a list with the paths `fcs` (a
#'   folder), `samples` (the sample sheet) and `config`.
#'
#'   `example_cohort()`: a list with
#'   * `files`: the paths returned by `simulate_cohort()`
#'   * `samples`: the sample sheet; `group_of`, `batch_of`: named vectors of the
#'     cohort and the measurement day of each sample
#'   * `spec`: the population definitions
#'   * `reads`: per sample, the result of [read_fcs_resolved()]
#'   * `panel_of`: the panel of each sample, from [fingerprint_panels()]
#'   * `transform`: the intensity transform, from [make_transform()]
#'   * `gates`, `verdicts`: per sample, the results of [apply_gate_hierarchy()]
#'     and [staining_verdict()]
#'   * `pops`: per sample, the transformed values (`tmat`), the `thresholds`
#'     with their `details`, and the result of [score_populations()] (`scored`)
#'   * `recon`: per sample, the values the gating figures draw
#'   * `thresholds`, `freq`, `mfi`: tables of the cuts, the population
#'     frequencies and the marker intensities per population
#'   * `cells`: a table of the CD45+ cells with their markers, population,
#'     sample data and two coordinates, `umap_1` and `umap_2`. To save time
#'     these are the first two principal components, not a UMAP; see
#'     [run_umap()].
#' @examples
#' set.seed(1)
#' paths <- simulate_cohort(tempfile("cohort"), n_donors = 4, n_cells = 500)
#' list.files(paths$fcs)
#' read.csv(paths$samples)
#'
#' x <- example_cohort()
#' names(x)
#' head(x$freq)
#' @export
simulate_cohort <- function(dir, n_donors = 8L, n_cells = 2000L) {
    fcs <- file.path(dir, "fcs")
    dir.create(fcs, recursive = TRUE, showWarnings = FALSE)
    id <- sprintf("S%02d", seq_len(n_donors))
    sheet <- data.frame(
        file = paste0(id, ".fcs"),
        sample_id = id,
        patient_id = sprintf("D%02d", seq_len(n_donors)),
        is_control = FALSE,
        cohort = rep(c("control", "patient"), length.out = n_donors),
        day = rep(c("day1", "day1", "day2", "day2"), length.out = n_donors),
        age_years = round(stats::rnorm(n_donors, 50, 9)),
        sex = rep(c("female", "male", "male", "female"), length.out = n_donors),
        stringsAsFactors = FALSE
    )
    dyes <- c(
        Viability = "APC-Fire 750-A",
        CD45 = "BV785-A",
        CD3 = "FITC-A",
        CD4 = "BV421-A",
        CD8 = "PE-A",
        CD19 = "APC-A",
        CD14 = "PE-Cy7-A",
        CD38 = "BV605-A"
    )
    for (i in seq_len(n_donors)) {
        ex <- sim_events(
            n_cells,
            sheet$cohort[i] == "patient",
            sheet$day[i] == "day2"
        )
        nm <- colnames(ex)
        colnames(ex) <- ifelse(nm %in% names(dyes), dyes[nm], nm)
        top <- ifelse(nm == "Time", 100, 262144)
        p <- data.frame(
            name = colnames(ex),
            desc = ifelse(nm %in% names(dyes), nm, NA),
            range = top,
            minRange = 0,
            maxRange = top,
            stringsAsFactors = FALSE,
            row.names = paste0("$P", seq_along(nm))
        )
        ff <- flowCore::flowFrame(
            ex,
            methods::new("AnnotatedDataFrame", data = p)
        )
        flowCore::keyword(ff)[["$DATE"]] <- if (sheet$day[i] == "day2") {
            "08-JAN-2024"
        } else {
            "01-JAN-2024"
        }
        suppressWarnings(flowCore::write.FCS(ff, file.path(fcs, sheet$file[i])))
    }
    utils::write.csv(sheet, file.path(dir, "samples.csv"), row.names = FALSE)
    yaml::write_yaml(
        list(populations = example_spec()),
        file.path(dir, "panel.yaml")
    )
    invisible(list(
        fcs = fcs,
        samples = file.path(dir, "samples.csv"),
        config = file.path(dir, "panel.yaml")
    ))
}

# The population definitions of the simulated cohort.
example_spec <- function() {
    list(
        "CD4 T cells" = list(CD3 = "above", CD4 = "above", CD8 = "below"),
        "CD8 T cells" = list(CD3 = "above", CD8 = "above", CD4 = "below"),
        "B cells" = list(CD19 = "above", CD3 = "below"),
        "Monocytes" = list(CD14 = "above", CD3 = "below")
    )
}

#' @rdname simulate_cohort
#' @export
example_cohort <- function(n_donors = 8L, n_cells = 2000L) {
    old <- options(cyRAVEN.verbose = "none")
    on.exit(options(old), add = TRUE)
    files <- simulate_cohort(tempfile("example_cohort"), n_donors, n_cells)
    sheet <- utils::read.csv(files$samples, stringsAsFactors = FALSE)
    ids <- stats::setNames(sheet$sample_id, sheet$sample_id)
    reads <- lapply(ids, function(s) {
        f <- file.path(files$fcs, paste0(s, ".fcs"))
        rd <- read_fcs_resolved(f, sample_id = s)
        rd$path <- f # the exporters read the file again
        rd$compensation <- attr(
            maybe_compensate(rd$exprs, rd$keywords),
            "compensation"
        )
        rd
    })
    fp <- fingerprint_panels(reads)
    tr <- make_transform(
        "arcsinh",
        cofactor = derive_cofactor_pooled(reads, ids)
    )
    spec <- resolve_population_parents(example_spec())
    gates <- lapply(
        reads,
        apply_gate_hierarchy,
        cofactor = tr$params$cofactor,
        transform = tr
    )
    verdicts <- lapply(gates, staining_verdict, declared_control = FALSE)
    markers <- c("CD3", "CD4", "CD8", "CD19", "CD14", "CD38")
    pops <- lapply(ids, function(s) {
        rd <- reads[[s]]
        parent <- gates[[s]]$masks$cd45_pos
        tmat <- vapply(
            markers,
            function(m) tr$fn(rd$exprs[, rd$marker_cols[[m]]], m),
            numeric(nrow(rd$exprs))
        )
        det <- lapply(stats::setNames(markers, markers), function(m) {
            resolve_threshold(m, tmat[parent, m])
        })
        thr <- vapply(det, function(d) d$threshold, numeric(1))
        list(
            tmat = tmat,
            thresholds = thr,
            details = det,
            scored = score_populations(tmat, thr, parent, spec)
        )
    })
    recon <- lapply(ids, function(s) {
        g <- gates[[s]]
        sg <- g$scatter_gate
        parent <- g$masks$cd45_pos
        list(
            sample_id = s,
            panel = fp$assignment[[s]],
            verdict = verdicts[[s]]$verdict,
            fsc_log10 = sg$fsc_log10,
            ssc_log10 = sg$ssc_log10,
            cd45 = g$cd45_x,
            gate = sg[c("fsc_lo", "fsc_hi", "ssc_lo", "ssc_hi")],
            cd45_threshold = g$cd45_threshold,
            thresholds = pops[[s]]$details,
            marker_densities = lapply(
                stats::setNames(markers, markers),
                function(m) {
                    pops[[s]]$tmat[parent, m]
                }
            )
        )
    })
    each <- function(f) {
        d <- do.call(rbind, lapply(ids, f))
        rownames(d) <- NULL
        d
    }
    info <- function(s) {
        data.frame(
            sample_id = s,
            panel = fp$assignment[[s]],
            stringsAsFactors = FALSE
        )
    }
    thr <- each(function(s) {
        data.frame(
            info(s),
            marker = markers,
            threshold = pops[[s]]$thresholds,
            source = vapply(pops[[s]]$details, function(d) d$source, ""),
            needs_review = vapply(
                pops[[s]]$details,
                function(d) isTRUE(d$needs_review),
                NA
            ),
            is_control = FALSE,
            qc_status = verdicts[[s]]$qc_status
        )
    })
    freq <- each(function(s) {
        n <- vapply(pops[[s]]$scored$masks, sum, integer(1))
        data.frame(
            info(s),
            population = names(n),
            count = n,
            pct_of_cd45_pos = 100 * n / sum(gates[[s]]$masks$cd45_pos),
            is_control = FALSE,
            qc_status = verdicts[[s]]$qc_status
        )
    })
    mfi <- each(function(s) {
        do.call(
            rbind,
            lapply(names(pops[[s]]$scored$masks), function(p) {
                y <- pops[[s]]$tmat[pops[[s]]$scored$masks[[p]], , drop = FALSE]
                data.frame(
                    info(s),
                    population = p,
                    n_cells = nrow(y),
                    marker = markers,
                    median_asinh = apply(y, 2L, stats::median),
                    pct_positive = 100 *
                        colMeans(sweep(y, 2L, pops[[s]]$thresholds, ">")),
                    is_control = FALSE,
                    qc_status = verdicts[[s]]$qc_status
                )
            })
        )
    })
    cells <- each(function(s) {
        i <- which(gates[[s]]$masks$cd45_pos)
        data.frame(
            pops[[s]]$tmat[i, ],
            info(s),
            event_index = i,
            population_label = as.character(pops[[s]]$scored$labels[i])
        )
    })
    cells <- cbind(
        cells,
        sheet[
            match(cells$sample_id, sheet$sample_id),
            c("patient_id", "cohort", "day")
        ]
    )
    pc <- stats::prcomp(cells[, markers[markers != "CD38"]], rank. = 2L)$x
    cells$umap_1 <- pc[, 1L]
    cells$umap_2 <- pc[, 2L]
    rownames(cells) <- NULL
    list(
        files = files,
        samples = sheet,
        spec = spec,
        group_of = stats::setNames(sheet$cohort, ids),
        batch_of = stats::setNames(sheet$day, ids),
        reads = reads,
        panel_of = fp$assignment,
        transform = tr,
        gates = gates,
        verdicts = verdicts,
        pops = pops,
        recon = recon,
        thresholds = thr,
        freq = freq,
        mfi = mfi,
        cells = cells
    )
}
