# A synthetic acquisition with the parts a CyTOF file has: cells, doublets with
# twice the DNA, debris, calibration beads, and beads stuck to cells.
mass_synth <- function(n = 6000L, seed = 1L) {
    withr::with_seed(seed, {
        kind <- rep(
            c("cell", "doublet", "debris", "bead", "bead_cell"),
            c(n, n / 10, n / 10, n / 20, n / 100)
        )
        N <- length(kind)
        dna <- exp(stats::rnorm(N, log(1500), 0.12)) *
            ifelse(kind == "doublet", 2, 1)
        dna[kind == "debris"] <- stats::rexp(n / 10, 1 / 30)
        dna[kind == "bead"] <- stats::rexp(n / 20, 1)
        ce <- stats::rexp(N, 1)
        b <- kind %in% c("bead", "bead_cell")
        ce[b] <- exp(stats::rnorm(sum(b), log(2500), 0.05))
        t <- seq_along(kind) %% 2 == 0
        cd3 <- ifelse(t, stats::rgamma(N, 8, 0.1), stats::rexp(N, 1))
        len <- exp(stats::rnorm(N, log(30), 0.12)) *
            ifelse(kind == "doublet", 1.5, 1)
        ex <- cbind(
            Time = as.numeric(seq_len(N)),
            Event_length = len,
            Ce140Di = ce,
            Er170Di = cd3,
            Y89Di = stats::rgamma(N, 9, 0.1),
            Ir191Di = dna / 1.7,
            Ir193Di = dna,
            Yb171Di = stats::rexp(N, 1),
            Residual = stats::rgamma(N, 20, 0.2) *
                ifelse(kind == "doublet", 3, 1)
        )
        list(
            ex = ex,
            kind = kind,
            desc = c(
                NA,
                NA,
                "140Ce_Bead",
                "170Er_CD3",
                "89Y_CD45",
                "191Ir_DNA1",
                "193Ir_DNA2",
                "171Yb",
                NA
            )
        )
    })
}
mass_file <- function(x, path = tempfile(fileext = ".fcs"), kw = list()) {
    ff <- flowCore::flowFrame(x$ex)
    p <- flowCore::pData(flowCore::parameters(ff))
    p$desc <- x$desc
    flowCore::pData(flowCore::parameters(ff)) <- p
    flowCore::keyword(ff) <- c(
        flowCore::keyword(ff),
        list(`$CYT` = "DVSSCIENCES-CYTOF", FluidigmNormalized = "True"),
        kw
    )
    suppressWarnings(flowCore::write.FCS(ff, path))
    path
}

test_that("isotopes and targets are read however the file writes them", {
    expect_equal(
        mass_isotope(c(
            "Yb176Di",
            "(Yb176)Dd",
            "X.Yb176.Di",
            "176Yb",
            "CD3",
            "Time"
        )),
        c("Yb176", "Yb176", "Yb176", "Yb176", NA, NA)
    )
    expect_equal(
        mass_target(c(
            "170Er_CD3",
            "CD3_170Er",
            "197Au_CD197_CCR7",
            "HLADR",
            "173Yb_HLA_DR",
            "191Ir_191Ir",
            "103Rh",
            "190BCKG_BCKG",
            NA,
            "140Ce_Bead"
        )),
        c("CD3", "CD3", "CD197", "HLA-DR", "HLA-DR", "", "", "", "", "")
    )
    # the first CyTOF software: exact masses, and a channel summed over isotopes
    expect_equal(
        mass_isotope(
            c(
                "Ir(190.960)-Dual",
                "Cd(109.903)-Dual",
                "Cd(110,111,112,114)",
                "Cell_length",
                "Ir(192.962)-Dual"
            ),
            strict = TRUE
        ),
        c("Ir191", "Cd110", "Cd110_114", NA, "Ir193")
    )
    # the same names after read.FCS(alter.names = TRUE)
    expect_equal(
        mass_isotope(
            make.names(c(
                "Ir(190.960)-Dual",
                "Cd(110,111,112,114)",
                "Cd(109.903)-Dual"
            )),
            strict = TRUE
        ),
        c("Ir191", "Cd110_114", "Cd110")
    )
    r <- resolve_mass_channels(
        c(
            "Cd(109.903)-Dual",
            "Cd(110,111,112,114)",
            "Ir(190.960)-Dual",
            "Ir(192.962)-Dual",
            "Cell_length",
            "Time"
        ),
        c("110-CD3", "110_114-CD3", "191-DNA", "193-DNA", "Cell Length", NA)
    )
    expect_equal(r$technical[["dna"]], 4L)
    expect_true(all(c(1L, 2L) %in% r$markers))
    expect_false(any(c(3L, 4L) %in% r$markers))
    # no spill route from a summed channel
    expect_false(any(
        c("Cd110_114") %in%
            unlist(mass_spill_routes(c("Cd110", "Cd111", "Cd110_114"))[, 1:2])
    ))
})

test_that("unlabelled channels on viability metals are named, labelled ones are not", {
    # the channel names of an MDIPA whole-blood file (Capelle et al. 2023)
    nm <- c(
        "Time",
        "Y89Di",
        "Rh103Di",
        "Ce140Di",
        "Nd145Di",
        "Ir191Di",
        "Ir193Di",
        "Pt195Di",
        "Pt196Di",
        "Pt198Di",
        "Width"
    )
    ds <- c(
        NA,
        "89Y_CD45",
        "103Rh",
        "140Ce_Bead",
        "145Nd_CD4",
        "191Ir_191Ir",
        "193Ir_193Ir",
        "195Pt_195Pt",
        "196Pt_196Pt",
        "198Pt_198Pt",
        NA
    )
    expect_equal(
        viability_metal_candidates(nm, ds),
        c("Rh103", "Pt195", "Pt196", "Pt198")
    )
    # a labelled stain is found by name and is no candidate
    expect_equal(
        viability_metal_candidates(
            c("Pt195Di", "Er170Di"),
            c("195Pt_Cisplatin", "170Er_CD3")
        ),
        character(0)
    )
    expect_equal(
        detect_viability_marker(names(
            resolve_mass_channels(
                c("Pt195Di", "Er170Di"),
                c("195Pt_Cisplatin", "170Er_CD3")
            )$markers
        )),
        "Cisplatin"
    )
    # fluorescence names hold no isotope
    expect_equal(
        viability_metal_candidates(c("FSC-A", "BV421-A"), c(NA, "CD3")),
        character(0)
    )
})

test_that("only isotopes with a target are markers", {
    nm <- c(
        "Time",
        "Event_length",
        "Ce140Di",
        "Pd102Di",
        "Er170Di",
        "Pt195Di",
        "Ir191Di",
        "Ir193Di",
        "Center",
        "beadDist"
    )
    ds <- c(NA, NA, NA, "BC1", "CD3", "195Pt", "DNA1", "DNA2", NA, NA)
    r <- resolve_mass_channels(nm, ds)
    expect_equal(r$markers, c(CD3 = 5L))
    expect_equal(
        r$technical[c("dna", "bead", "event_length", "time", "center")],
        c(dna = 8L, bead = 3L, event_length = 2L, time = 1L, center = 9L)
    )
    # the viability metal has no label, and is kept when named
    expect_equal(
        names(resolve_mass_channels(nm, ds, keep = "Pt195")$markers),
        c("CD3", "Pt195")
    )
    # an antibody on 140Ce: no bead channel
    expect_false(
        "bead" %in%
            names(
                resolve_mass_channels(nm, replace(ds, 3, "140Ce_CD8"))$technical
            )
    )
    # one antigen on two metals: both are named, or the one left has the plain
    # name
    two <- list(
        nm = c("Gd160Di", "Yb176Di"),
        ds = c("160Gd_CD45", "176Yb_CD45")
    )
    expect_equal(
        names(resolve_mass_channels(two$nm, two$ds)$markers),
        c("CD45_Gd160", "CD45_Yb176")
    )
    for (g in c("Gd160Di", "Gd160", "160Gd")) {
        expect_equal(
            resolve_mass_channels(two$nm, two$ds, ignore = g)$markers,
            c(CD45 = 2L)
        )
    }
    # files that carry marker names only
    expect_equal(
        names(
            resolve_mass_channels(
                c("Time", "Cell_length", "DNA1", "CD4", "HLA.DR", "label"),
                rep(" ", 6)
            )$markers
        ),
        c("CD4", "HLA-DR")
    )
})

test_that("beads, debris and doublets are removed and cells are kept", {
    x <- mass_synth()
    f <- mass_file(x)
    expect_error(suppressMessages(read_fcs_resolved(f)), "--platform mass")
    rd <- suppressMessages(read_fcs_resolved(f, platform = "mass"))
    expect_setequal(names(rd$marker_cols), c("CD3", "CD45"))
    g <- suppressMessages(apply_gate_hierarchy(rd, 5))
    kept <- tapply(g$masks$single_cells, x$kind, mean)
    expect_gt(kept[["cell"]], 0.97)
    expect_lt(max(kept[c("doublet", "debris", "bead", "bead_cell")]), 0.02)
    # the cuts alone reproduce the masks, in the file's own units
    app <- function(l, m) {
        for (i in seq_len(nrow(l))) {
            v <- rd$exprs[, l$channel[i]]
            if (is.finite(l$lo[i])) {
                m <- m & v > l$lo[i]
            }
            if (is.finite(l$hi[i])) m <- m & v < l$hi[i]
        }
        m
    }
    m1 <- app(g$scatter_gate$limits, rep(TRUE, nrow(rd$exprs)))
    expect_identical(m1, g$masks$leukocytes)
    expect_identical(app(g$singlet$limits, m1), g$masks$single_cells)

    t <- mass_event_tables(list(a = rd), list(a = g))$samples
    expect_equal(t$normalised, "yes")
    expect_equal(
        t$bead_events,
        sum(x$kind %in% c("bead", "bead_cell")),
        tolerance = 0.02
    )
    expect_equal(t$cells, t$singlets + t$dna_doublets + t$removed_by_pulse)
})

test_that("a file without beads or DNA still gates, and says so", {
    x <- mass_synth()
    x$ex[, "Ce140Di"] <- stats::runif(nrow(x$ex))
    rd <- suppressMessages(read_fcs_resolved(mass_file(x), platform = "mass"))
    g <- mass_event_gates(rd)
    expect_false("bead" %in% g$scatter$limits$measure)
    rd$technical <- rd$technical[setdiff(names(rd$technical), "dna")]
    expect_warning(mass_event_gates(rd), "NOT removed")
})

test_that("transformed values and fluorescence options are refused", {
    x <- mass_synth()
    x$ex[, -(1:2)] <- asinh(x$ex[, -(1:2)] / 5)
    expect_error(
        suppressMessages(read_fcs_resolved(mass_file(x), platform = "mass")),
        "ion counts"
    )
    expect_error(
        check_mass_options(list(single_stains = "x", transform = "logicle")),
        "--single-stains, --transform logicle"
    )
    expect_true(check_mass_options(list(transform = "arcsinh")))
})

test_that("bead drift is the ratio of the beads' highest to lowest signal", {
    expect_equal(bead_drift(rep(c(100, 130), each = 500)), 1.3)
    expect_true(is.na(bead_drift(rep(100, 100))))
})

test_that("the zero spike of ion counts does not hide a positive population", {
    x <- withr::with_seed(
        3,
        asinh(
            c(
                rep(0, 60000),
                stats::rexp(35000, 1 / 2),
                stats::rgamma(1500, 20, 0.1)
            ) /
                5
        )
    )
    expect_true(is.na(density_valley(x, floor = 0)))
    withr::local_options(count_scale_option(5))
    v <- density_valley(x, floor = 0)
    expect_gt(v, asinh(10 / 5))
    expect_lt(v, asinh(120 / 5))
    # nothing positive: the tail rule never calls background positive
    neg <- withr::with_seed(
        4,
        asinh(c(rep(0, 20000), stats::rexp(20000, 1)) / 5)
    )
    expect_gte(tail_threshold(neg), asinh(10 / 5) - 1e-12)
})

test_that("a mostly positive marker with no minimum is cut at the background limit", {
    # O6. CD3 in PBMC: 73% of cells carry it, a few hundred events and no
    # significant dip. The tail gate went above every event.
    x <- withr::with_seed(
        5,
        asinh(c(stats::rexp(110, 1), stats::rgamma(290, 6, 0.06)) / 5)
    )
    withr::local_options(count_scale_option(5))
    r <- resolve_threshold("CD3", x, floor = 0)
    expect_identical(r$source, "count_background")
    expect_equal(r$threshold, asinh(10 / 5), tolerance = 0.02)
    expect_gt(mean(x > r$threshold), 0.6)
    # a mostly negative marker keeps the tail gate above the negative cells
    neg <- withr::with_seed(
        6,
        asinh(c(stats::rexp(3000, 1), stats::rgamma(60, 6, 0.06)) / 5)
    )
    expect_false(identical(
        resolve_threshold("CD20", neg, floor = 0)$source,
        "count_background"
    ))
    # a viability stain floored at the live mode: live cells above 10 counts are
    # not dead
    vx <- withr::with_seed(
        7,
        asinh(
            c(stats::rgamma(20000, 8, 0.25), stats::rgamma(400, 10, 0.01)) / 5
        )
    )
    vr <- resolve_threshold(
        "103-Viability",
        vx,
        floor = live_mode(vx),
        prefer = "lowest",
        tail_gate = TRUE
    )
    expect_false(identical(vr$source, "count_background"))
    expect_gt(mean(vx < vr$threshold), 0.9)
    # fluorescence: unchanged
    withr::local_options(list(cyraven.count_scale = NULL))
    expect_false(identical(
        resolve_threshold("CD3", x, floor = 0)$source,
        "count_background"
    ))
})

test_that("whole counts are spread, values with decimals are not touched", {
    s <- asinh(1 / 5)
    n <- rep(1:9, 1000)
    y <- 5 * sinh(spread_counts(asinh(n / 5), s))
    expect_true(all(y <= n + 1e-9 & y > n - 1 - 1e-9))
    expect_gt(length(unique(round(y, 3))), 2000)
    d <- asinh((n - 0.3) / 5)
    expect_identical(spread_counts(d, s), d)
})

test_that("CD45 is cut at the background limit where every cell carries it", {
    rd <- suppressMessages(read_fcs_resolved(
        mass_file(mass_synth()),
        platform = "mass"
    ))
    g <- suppressMessages(apply_gate_hierarchy(rd, 5))
    expect_equal(g$cd45_source, "count_background")
    expect_equal(g$cd45_threshold, asinh(10 / 5))
    expect_gt(sum(g$masks$cd45_pos) / sum(g$masks$live_cells), 0.99)
    # the count rules end with the call
    expect_null(getOption("cyraven.count_scale"))
})

test_that("CD45lo CD66b+ granulocytes stay in the CD45+ parent of mass data", {
    x <- mass_synth()
    cell <- x$kind == "cell"
    # half the cells are granulocytes: CD45 at the background, as on 89Y in
    # whole blood, and CD66b bright; the others CD45+ and CD66b-negative
    gran <- cell & seq_along(cell) %% 2 == 1
    N <- nrow(x$ex)
    withr::with_seed(2, {
        x$ex[gran, "Y89Di"] <- stats::rexp(sum(gran), 1 / 3)
        cd66 <- ifelse(gran, stats::rgamma(N, 9, 0.1), stats::rexp(N, 1))
    })
    base <- x
    x$ex <- cbind(x$ex, Yb172Di = cd66)
    x$desc <- c(x$desc, "172Yb_CD66b")
    rd <- suppressMessages(read_fcs_resolved(mass_file(x), platform = "mass"))
    g <- suppressMessages(apply_gate_hierarchy(rd, 5))
    expect_equal(g$cd45_or$marker, "CD66b")
    expect_equal(g$cd45_or$threshold, asinh(10 / 5))
    live_gran <- g$masks$live_cells & gran
    expect_gt(sum(live_gran), 1000)
    expect_gt(mean(g$masks$cd45_pos[live_gran]), 0.99)
    # the parent rebuilt from its parts is the parent the gate made
    expect_identical(
        g$masks$live_cells &
            cd45_parent_pass(g$cd45_x, g$cd45_threshold, g$cd45_or),
        g$masks$cd45_pos
    )
    # without CD66b in the panel the same events fall below the CD45 cut
    b <- base
    b$ex <- cbind(b$ex, Yb172Di = cd66)
    b$desc <- c(b$desc, "172Yb")
    g0 <- suppressMessages(apply_gate_hierarchy(
        suppressMessages(read_fcs_resolved(mass_file(b), platform = "mass")),
        5
    ))
    expect_null(g0$cd45_or)
    expect_lt(mean(g0$masks$cd45_pos[g0$masks$live_cells & gran]), 0.5)
    # a CD45 cut given in the configuration is applied as given
    gc <- suppressMessages(apply_gate_hierarchy(
        rd,
        5,
        cfg = list(CD45 = list(threshold = 2))
    ))
    expect_null(gc$cd45_or)
    expect_equal(cd45_or_marker(c("CD3", "CD66b", "CD66bx")), "CD66b")
    expect_true(is.na(cd45_or_marker(c("CD3", "CD66", "CD66ace"))))
})

test_that("a marker with no minimum takes its negative limit from cells the config excludes", {
    spec <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above"),
        `CD34+ progenitors` = list(
            CD3 = "below",
            CD14 = "below",
            CD34 = "above"
        )
    ))
    set.seed(4)
    n <- 20000
    t_cell <- stats::runif(n) < 0.3
    prog <- !t_cell & stats::runif(n) < 0.03
    # negatives with a long right tail on ion counts, a small bright mode
    cd34 <- ifelse(prog, stats::rnorm(n, 4, 0.4), abs(stats::rt(n, 3)) * 0.5)
    x <- cbind(
        CD3 = ifelse(
            t_cell,
            stats::rnorm(n, 4, 0.3),
            stats::rnorm(n, 0.2, 0.3)
        ),
        CD14 = stats::rnorm(n, 0.2, 0.3),
        CD34 = cd34
    )
    nr <- negative_reference_cut(
        "CD34",
        x,
        list(CD3 = 2, CD14 = 2, CD34 = 1.44),
        spec
    )
    expect_identical(nr$from, c("CD3", "CD14"))
    expect_gt(nr$n, 5000)
    expect_gt(nr$threshold, 1.44)
    expect_lt(mean(x[, "CD34"] > nr$threshold & !t_cell), 0.05)
    # the raised cut leaves purer positives, so it is accepted
    nr2 <- negative_reference_cut(
        "CD34",
        x,
        list(CD3 = 2, CD14 = 2),
        spec,
        current = 1.44
    )
    expect_true(nr2$accepted)
    expect_lt(nr2$ref_share_raised, nr2$ref_share_current)
    # no population positive for the marker, or none excluding a marker: no
    # reference
    expect_null(negative_reference_cut("CD3", x, list(CD3 = 2, CD14 = 2), spec))
})

test_that("a negative reference topped by cell conjugates does not raise the cut", {
    spec <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above"),
        `B cells` = list(CD3 = "below", CD19 = "above")
    ))
    set.seed(5)
    n <- 40000
    t_cell <- stats::runif(n) < 0.4
    b_cell <- !t_cell & stats::runif(n) < 0.02
    conj <- t_cell & stats::runif(n) < 0.01 # T-B conjugates, CD19 bright
    cd19 <- ifelse(
        b_cell | conj,
        stats::rnorm(n, 3.5, 0.5),
        abs(stats::rnorm(n, 0, 0.35))
    )
    x <- cbind(
        CD3 = ifelse(
            t_cell,
            stats::rnorm(n, 4, 0.3),
            stats::rnorm(n, 0.2, 0.3)
        ),
        CD19 = cd19
    )
    nr <- negative_reference_cut("CD19", x, list(CD3 = 2), spec, current = 1.44)
    expect_gt(nr$threshold, 2.5) # the conjugates set the 99.5th percentile
    expect_false(nr$accepted)
    expect_gt(nr$ref_share_raised, nr$ref_share_current)
})

test_that("a reference raise that would cut through the positive population is refused", {
    spec <- resolve_population_parents(list(
        `T cells` = list(CD3 = "above", CD66 = "below"),
        Granulocytes = list(CD3 = "below", CD66 = "above")
    ))
    set.seed(6)
    n <- 20000
    gran <- stats::runif(n) < 0.6
    t_cell <- !gran & stats::runif(n) < 0.4
    # 5% of the CD66+ events carry CD3 like T cells (conjugates, CD66
    # background)
    conj <- gran & stats::runif(n) < 0.05
    cd3 <- ifelse(
        t_cell | conj,
        stats::rnorm(n, 4.5, 0.4),
        abs(stats::rnorm(n, 0, 0.3))
    )
    x <- cbind(
        CD3 = cd3,
        CD66 = ifelse(gran, stats::rnorm(n, 4, 0.4), stats::rnorm(n, 0.3, 0.3))
    )
    nr <- negative_reference_cut(
        "CD3",
        x,
        list(CD66 = 1.44),
        spec,
        current = 1.44
    )
    expect_gt(nr$threshold, 4) # the 99.5th percentile is inside the T cells
    # the old test alone would accept it
    expect_lt(nr$ref_share_raised, nr$ref_share_current)
    expect_lt(nr$negative_frac_band, 0.5)
    expect_false(nr$accepted)
    # the same data with negative values and no conjugates: accepted
    cd3b <- ifelse(
        t_cell,
        stats::rnorm(n, 4.5, 0.4),
        abs(stats::rt(n, 3)) * 0.6
    )
    xb <- cbind(CD3 = cd3b, CD66 = x[, "CD66"])
    nb <- negative_reference_cut(
        "CD3",
        xb,
        list(CD66 = 1.44),
        spec,
        current = 1.44
    )
    expect_gt(nb$negative_frac_band, 0.5)
    expect_true(nb$accepted)
})
