# Mass cytometry (CyTOF)
#
# A mass cytometer measures metal ions. There is no scatter, no autofluorescence
# and no photon noise, and the files contain calibration beads. The DNA
# intercalator, the event length and, on recent instruments, four parameters of
# the Gaussian fitted to each ion cloud replace the scatter and singlet gates.
#
# Every step is a cut on one channel:
# 1. cells: no bead metal (140Ce), DNA above the debris
# 2. singlets: DNA below the doublets, which carry twice the DNA and lie log(2)
#    above the singlets; event length and the Gaussian parameters inside the
#    range of the singlets
#
# The live, CD45 and population gates are those used for fluorescence, on
# arcsinh(counts / 5), the usual scale for this technique (Bendall et al. 2011;
# Nowicka et al. 2017).
#
# Normalisation with the beads is done before, by the instrument software or
# CATALYST. What the beads left in a file show about it is reported
# (mass_events.csv).

MASS_COFACTOR <- 5
# Ion counts a channel can show without the marker. In bead events, which hold
# no cell, 99.5% of the values of a typical channel were at or below 2 to 6
# counts in five public acquisitions (Zenodo 8382970, Figshare 25351981).
MASS_BACKGROUND <- 10
MASS_PULSE <- c(
    center = "^Center$",
    offset = "^Offset$",
    width = "^Width$",
    residual = "^Residual$"
)

#' Declare that intensities are ion counts, for the rules that place cuts
#'
#' [density_valley()] and [tail_threshold()] are reached from many places, each
#' holding transformed values only, so the scale is stated once, as an option.
#' @param cofactor the arcsinh cofactor, or NULL for fluorescence.
#' @return the option list, for `options()` or `withr::local_options()`.
#' @keywords internal
count_scale_option <- function(cofactor) {
    list(
        cyraven.count_scale = if (!is.null(cofactor)) {
            list(
                spike = asinh(1 / cofactor),
                background = asinh(MASS_BACKGROUND / cofactor)
            )
        }
    )
}

#' The scale of ion counts in force
#' @return NULL for fluorescence; else list(spike, background), the transformed
#'   values of one count and of `MASS_BACKGROUND` counts.
#' @keywords internal
count_scale <- function() getOption("cyraven.count_scale")

#' Spread whole ion counts over their interval
#'
#' Some software writes whole numbers. On an arcsinh scale 1, 2 and 3 counts
#' then stand apart like separate populations. Each count n is spread evenly
#' over (n - 1, n], as the acquisition software's own randomisation does, by a
#' fixed sequence rather than random numbers. Values with decimals are returned
#' as they are.
#' @param x arcsinh values.
#' @param spike arcsinh value of one count.
#' @return `x`, spread where it held whole counts.
#' @keywords internal
spread_counts <- function(x, spike) {
    one <- sinh(spike)
    n <- sinh(x) / one
    if (mean(abs(n - round(n)) < 1e-4) < 0.9) {
        return(x)
    }
    asinh(one * (n - (seq_along(n) * 0.6180339887) %% 1))
}

#' Is this run on mass cytometry files
#' @param opt parsed options.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
is_mass_run <- function(opt) identical(opt[["platform", exact = TRUE]], "mass")

#' Is this a mass cytometry file
#'
#' Recognised by FCS 3.2 `$PnTYPE` "Mass", by `$CYT`, or by at least three
#' channels named as a metal isotope with the `Di`/`Dd` suffix the acquisition
#' software writes.
#' @param nm `$PnN` values.
#' @param kw keyword list.
#' @return TRUE or FALSE, with the number of isotope channels as attribute
#'   `isotopes`.
#' @keywords internal
is_mass_cytometry <- function(nm, kw = list()) {
    types <- vapply(
        seq_along(nm),
        function(i) {
            as.character(kw[[paste0("$P", i, "TYPE")]] %||% "")[1]
        },
        ""
    )
    cyt <- as.character(kw[["$CYT"]] %||% "")[1]
    iso <- sum(!is.na(mass_isotope(nm, strict = TRUE)))
    structure(
        any(tolower(types) == "mass") ||
            grepl(
                "cytof|helios|hyperion|fluidigm|standard biotools",
                cyt,
                ignore.case = TRUE
            ) ||
            iso >= 3L,
        isotopes = iso
    )
}

#' The isotope a channel measures, written as element and mass ("Yb176")
#'
#' Reads `Yb176Di`, `(Yb176)Dd`, `X.Yb176.Di` (the same after R made the name
#' valid), `Yb176` and `176Yb`, and the names of the first CyTOF software,
#' `Ir(190.960)-Dual`, which give the exact mass (the nominal mass is its
#' rounded value). A channel that software summed over several isotopes,
#' `Cd(110,111,112,114)`, reads as `Cd110_114`. Without these, an open
#' bone-marrow file showed no isotope at all: its DNA channels were not found
#' and debris and doublets stayed in.
#' @param x channel names.
#' @param strict TRUE to accept only names with an acquisition suffix (`Di`,
#'   `Dd`) or in the first software's form.
#' @return character vector, NA where the name is no isotope.
#' @keywords internal
mass_isotope <- function(x, strict = FALSE) {
    x0 <- trimws(as.character(x))
    one <- "^([A-Z][a-z]?)\\(([0-9]{2,3}(\\.[0-9]+)?)\\)(-?(Dual|Pulse|Di|Dd))?$"
    many <- "^([A-Z][a-z]?)\\(([0-9]{2,3})((,[0-9]{2,3})+)\\)(-?(Dual|Pulse|Di|Dd))?$"
    v1 <- grepl(one, x0)
    vm <- grepl(many, x0)
    old <- rep(NA_character_, length(x0))
    old[v1] <- paste0(
        sub(one, "\\1", x0[v1]),
        round(as.numeric(sub(one, "\\2", x0[v1])))
    )
    old[vm] <- paste0(
        sub(many, "\\1", x0[vm]),
        sub(many, "\\2", x0[vm]),
        "_",
        sub(".*,", "", sub(many, "\\3", x0[vm]))
    )
    # The same after read.FCS(alter.names = TRUE): "Ir.190.960..Dual" and
    # "Cd.110.111.112.114.". Two number groups are a mass and its decimals,
    # three or more the isotopes of a summed channel.
    alt <- "^([A-Z][a-z]?)[.]([0-9]{2,3}(?:[.][0-9]+)+)[.]*(Dual|Pulse|Di|Dd)?$"
    va <- is.na(old) & grepl(alt, x0, perl = TRUE)
    if (any(va)) {
        el <- sub(alt, "\\1", x0[va], perl = TRUE)
        g <- strsplit(sub(alt, "\\2", x0[va], perl = TRUE), ".", fixed = TRUE)
        old[va] <- vapply(
            seq_along(g),
            function(i) {
                n <- g[[i]]
                if (length(n) == 2L) {
                    paste0(el[i], round(as.numeric(paste0(n[1], ".", n[2]))))
                } else {
                    paste0(el[i], n[1], "_", n[length(n)])
                }
            },
            character(1)
        )
    }
    # "(Yb176)Di" reads as "X.Yb176.Di" once R has made the name valid
    x <- gsub("[^A-Za-z0-9]", "", sub("^X[.]", "", as.character(x)))
    suf <- if (strict) "(Di|Dd)$" else "(Di|Dd)?$"
    a <- grepl(paste0("^[A-Z][a-z]?[0-9]{2,3}", suf), x)
    b <- grepl(paste0("^[0-9]{2,3}[A-Z][a-z]?", suf), x)
    core <- sub("(Di|Dd)$", "", x)
    out <- rep(NA_character_, length(x))
    out[a] <- core[a]
    out[b & !a] <- sub("^([0-9]+)([A-Za-z]+)$", "\\2\\1", core[b & !a])
    out[!is.na(old)] <- old[!is.na(old)]
    out
}

#' What a mass cytometry channel's label names
#'
#' Panels write the isotope into the label as well (`170Er_CD3`, `CD3_170Er`)
#' and often add the marker's other name (`197_CCR7`). The isotope is removed,
#' and a label that begins with a CD number is cut to it.
#' @param desc `$PnS` values.
#' @return character vector, "" where the label names no target.
#' @keywords internal
mass_target <- function(desc) {
    s <- trimws(as.character(desc))
    s[is.na(s)] <- ""
    iso <- "([0-9]{2,3}[A-Z][a-z]?|[A-Z][a-z]?[0-9]{2,3})(Di|Dd)?"
    s <- sub(paste0("^\\(?", iso, "\\)?([_ :-]+|$)"), "", s)
    s <- sub(paste0("[_ :-]+\\(?", iso, "\\)?$"), "", s)
    s[!is.na(mass_isotope(s))] <- ""
    s[grepl(
        "^([0-9]*bckg(_bckg)?|background|empty|blank|none|na|bead|beads|eq ?beads?)$",
        s,
        ignore.case = TRUE
    )] <- ""
    cd <- regmatches(s, regexpr("^CD[0-9]+[A-Za-z]*(?=_)", s, perl = TRUE))
    s[grepl("^CD[0-9]+[A-Za-z]*_", s)] <- cd
    sub("^HLA[ _.-]?DR$", "HLA-DR", s)
}

#' Which channels of a mass cytometry file are markers, and which are technical
#'
#' Markers are isotope channels whose label names a target. Background and
#' empty channels, the bead and DNA metals, barcodes (`BC1`, `Barcode_1`) and
#' columns that are no measurement (time, file number) are left out. In a file
#' without isotope names every column that is not technical is a marker.
#'
#' @param nm,desc `$PnN` and `$PnS` values.
#' @param keep names to keep although the panel gives them no target, written
#'   as isotope (`Pt195`), channel or label: the viability metal, most often.
#' @param ignore names of channels that are no markers here, see
#'   [ignore_channel_match()]. Applied before two metals of one antigen are told
#'   apart, so ignoring one of them leaves the other its plain name.
#' @return list(markers = named integer, technical = named integer with any of
#'   `dna`, `bead`, `event_length`, `center`, `offset`, `width`, `residual`,
#'   `time`; unused = names of isotope channels left out).
#' @keywords internal
resolve_mass_channels <- function(
    nm,
    desc,
    keep = character(0),
    ignore = character(0)
) {
    nm <- as.character(nm)
    desc <- as.character(desc)
    desc[is.na(desc) | !nzchar(trimws(desc))] <- NA_character_
    iso <- mass_isotope(nm)
    if (sum(!is.na(mass_isotope(nm, strict = TRUE)))) {
        iso <- mass_isotope(nm, strict = TRUE)
    }
    lab <- ifelse(
        is.na(iso),
        mass_target(ifelse(is.na(desc), nm, desc)),
        mass_target(desc)
    )
    first <- function(i) if (length(i)) i[1L] else NULL
    tech <- c(
        # 193Ir is the more abundant isotope of the two in the intercalator
        dna = first(c(
            which(iso %in% "Ir193"),
            which(iso %in% "Ir191"),
            which(grepl("^DNA[ _.-]?2$", lab, ignore.case = TRUE)),
            which(grepl("^DNA[ _.-]?1?$", lab, ignore.case = TRUE))
        )),
        # a target on 140Ce means the metal carries an antibody and no bead gate
        bead = first(which(iso %in% "Ce140" & !nzchar(lab))),
        event_length = first(which(grepl(
            "^(Event|Cell)[ _.]?length$",
            nm,
            ignore.case = TRUE
        ))),
        time = first(which(grepl("^Time$", nm, ignore.case = TRUE))),
        unlist(lapply(MASS_PULSE, function(p) {
            first(which(grepl(p, nm, ignore.case = TRUE)))
        }))
    )
    is_dna <- iso %in%
        c("Ir191", "Ir193") |
        grepl("^DNA[ _.-]?[12]?$", lab, ignore.case = TRUE)
    barcode <- grepl("^(bc|barcode)[ _.-]?[0-9]+$", lab, ignore.case = TRUE)
    aux <- grepl(
        paste0(
            "^(time|.*length|sample_?id|file_?num(ber)?|file|event(_number)?|label|individual|beaddist|bc_separation_dist|mahalanobis_dist|cluster.*|index|population)$"
        ),
        nm,
        ignore.case = TRUE
    )
    ok <- nzchar(lab) &
        !is_dna &
        !barcode &
        !aux &
        !seq_along(nm) %in% unname(tech)
    if (any(!is.na(iso))) {
        ok <- ok & !is.na(iso)
    }
    want <- keep[nzchar(keep)]
    asked <- rep(FALSE, length(nm))
    if (length(want)) {
        wi <- mass_isotope(want)
        for (j in seq_along(want)) {
            h <- which(
                (!is.na(wi[j]) & iso %in% wi[j]) |
                    nm %in% want[j] |
                    desc %in% want[j]
            )
            h <- h[!ok[h] & !h %in% unname(tech)]
            lab[h] <- want[j]
            asked[h] <- TRUE
        }
    }
    i <- which(ok | asked)
    if (length(ignore) && length(i)) {
        i <- i[
            !ignore_channel_match(lab[i], ignore) &
                !ignore_channel_match(nm[i], ignore) &
                !(iso[i] %in%
                    mass_isotope(ignore[!is.na(mass_isotope(ignore))]))
        ]
    }
    mk <- stats::setNames(i, lab[i])
    # two clones of one antigen stay apart rather than one being dropped
    dup <- names(mk) %in% names(mk)[duplicated(names(mk))]
    names(mk)[dup] <- paste0(names(mk)[dup], "_", iso[mk[dup]])
    list(
        markers = mk,
        technical = tech,
        unused = iso[
            !is.na(iso) &
                !seq_along(nm) %in% c(unname(mk), unname(tech)) &
                !is_dna
        ]
    )
}

#' Unlabelled channels on the metals of mass-cytometry viability stains
#'
#' The two metal viability stains are the rhodium intercalator (103Rh; the
#' live/dead indicator of the Maxpar Direct Immune Profiling Assay, applied
#' before fixation) and cisplatin (194-198Pt). Panels often leave their channel
#' without a target, e.g. "103Rh", so it is no marker and the viability dye is
#' not found by name. Both metals have other uses (Rh intercalator as a DNA
#' stain of fixed cells, platinum for barcoding), so this only names the
#' channels for the log; it does not pick one.
#' @param nm,desc `$PnN` and `$PnS` values.
#' @return isotope names (e.g. "Rh103") of unlabelled channels on these metals.
#' @keywords internal
viability_metal_candidates <- function(nm, desc) {
    iso <- mass_isotope(nm)
    if (!any(!is.na(iso))) {
        return(character(0))
    }
    desc <- as.character(desc)
    desc[is.na(desc)] <- ""
    lab <- mass_target(ifelse(nzchar(trimws(desc)), desc, nm))
    hit <- iso %in% c("Rh103", paste0("Pt", 194:198)) & !nzchar(lab)
    unique(iso[hit])
}

#' The granulocyte marker that joins CD45 in the mass-cytometry parent gate
#'
#' In the bivariate gating of the Maxpar Direct Immune Profiling Assay
#' (technical note PN 400248 B1) granulocytes are gated as CD45lo CD66b+ on a
#' CD45 vs CD66b plot of the live singlets, so CD66b+ events count as
#' leukocytes whatever their CD45.
#' @param markers marker names of the panel.
#' @return the CD66b marker name, or NA when the panel has none.
#' @keywords internal
cd45_or_marker <- function(markers) {
    hit <- markers[grepl("^CD66b($|[^0-9A-Za-z])", markers, ignore.case = TRUE)]
    if (length(hit)) hit[1] else NA_character_
}

#' Events in a sample's CD45+ parent, at a given CD45 cut
#'
#' `cd45_x > threshold`, OR-ed with the granulocyte condition the gate added in
#' mass data (`g$cd45_or`, see [cd45_or_marker()]). Every place that rebuilds
#' the parent goes through this, so the parent is the one the run counted.
#' @param cd45_x transformed CD45 values of every event.
#' @param threshold the CD45 cut (on the same scale).
#' @param or `g$cd45_or`: NULL, or list(marker, threshold, mask).
#' @return a logical vector over the events.
#' @keywords internal
cd45_parent_pass <- function(cd45_x, threshold, or = NULL) {
    p <- cd45_x > threshold
    if (!is.null(or$mask)) {
        p <- p | or$mask
    }
    p
}

#' Was the file normalised, by its own account
#'
#' @param kw keyword list.
#' @return "yes" where the instrument software or the file's name says so,
#'   "no" where the keyword says no, else "not stated".
#' @keywords internal
mass_normalised <- function(kw) {
    k <- kw[grepl("^Fluidigm ?Normali[sz]ed$", names(kw), ignore.case = TRUE)]
    if (length(k)) {
        return(
            if (
                grepl(
                    "^true$",
                    trimws(as.character(k[[1]])[1]),
                    ignore.case = TRUE
                )
            ) {
                "yes"
            } else {
                "no"
            }
        )
    }
    f <- paste(
        unlist(kw[intersect(c("$FIL", "FILENAME", "$COM"), names(kw))]),
        collapse = " "
    )
    if (grepl("normali[sz]ed|_norm[._]", f, ignore.case = TRUE)) {
        "yes, by file name"
    } else {
        "not stated"
    }
}

#' The cell peak of a DNA distribution, with its singlet limits
#'
#' Peaks at least a fifth as high as the tallest are candidates. One that sits
#' log(2) above a taller peak is that peak's doublets. The cell peak is the
#' highest-DNA candidate that is not.
#'
#' @param x arcsinh DNA values.
#' @return list(mode, sd_low, sd_high, valley_above), or NULL when there is no
#'   peak. The two spreads come from the half width at half maximum on each
#'   side, so a debris tail or a doublet shoulder does not enter them.
#' @keywords internal
dna_peak <- function(x) {
    x <- x[is.finite(x) & x > 1]
    if (length(x) < 200L) {
        return(NULL)
    }
    d <- stats::density(x, n = 1024L, bw = max(stats::bw.nrd0(x) / 2, 0.04))
    up <- which(diff(sign(diff(d$y))) == -2) + 1L
    up <- up[d$y[up] >= 0.2 * max(d$y)]
    if (!length(up)) {
        return(NULL)
    }
    p <- d$x[up]
    h <- d$y[up]
    doublet <- vapply(
        seq_along(p),
        function(k) any(abs(p[k] - p - log(2)) < 0.2 & h > h[k]),
        logical(1)
    )
    k <- max(which(!doublet))
    m <- p[k]
    low <- d$x[d$x < m & d$y < h[k] / 2]
    high <- d$x[d$x > m & d$y < h[k] / 2]
    hw <- sqrt(2 * log(2))
    sl <- if (length(low)) (m - max(low)) / hw else stats::mad(x)
    sh <- if (length(high)) (min(high) - m) / hw else sl
    v <- which(diff(sign(diff(d$y))) == 2) + 1L
    v <- v[d$x[v] > m + 0.15 & d$x[v] < m + 0.9]
    list(
        mode = m,
        sd_low = sl,
        sd_high = sh,
        valley_above = if (length(v)) d$x[v[which.min(d$y[v])]] else NA_real_
    )
}

#' The bead cut: below the cluster the calibration beads form in 140Ce
#'
#' Beads carry one fixed amount of the metal and form a tight cluster far above
#' every cell. There may be a handful or many, so a density valley is not a
#' dependable way to find them.
#'
#' @param x arcsinh 140Ce values.
#' @return list(cut, mode), both NA when there is no bead cluster.
#' @keywords internal
bead_cut <- function(x) {
    none <- list(cut = NA_real_, mode = NA_real_)
    h <- x[is.finite(x) & x > 3]
    if (length(h) < 20L) {
        return(none)
    }
    d <- stats::density(h)
    m <- d$x[which.max(d$y)]
    near <- abs(h - m) < 0.5
    if (mean(near) < 0.5) {
        return(none)
    }
    list(cut = m - 5 * max(0.05, stats::mad(h[near])), mode = m)
}

#' Cells and singlets of a mass cytometry file
#'
#' @param rd a list from [read_fcs_resolved()] with `platform = "mass"`.
#' @param k how many spreads from the singlets' median the event length and the
#'   Gaussian parameters may lie. The spread is taken on each side separately,
#'   because all of them are skewed.
#' @return list(scatter, singlet) in the form [derive_scatter_gate()] and
#'   [derive_singlet_band()] return, so every later step reads them alike. The
#'   two plotted axes are DNA (arcsinh) and log10 event length. `limits` in
#'   each is the table of cuts in ion counts: `channel`, `lo`, `hi`.
#' @keywords internal
mass_event_gates <- function(rd, k = 3) {
    ex <- rd$exprs
    tc <- rd$technical
    n <- nrow(ex)
    col <- function(w) if (w %in% names(tc)) ex[, tc[[w]]] else NULL
    chan <- function(w) rd$channel_names[[tc[[w]]]]
    A <- function(v) asinh(v / MASS_COFACTOR)
    inv <- function(v) MASS_COFACTOR * sinh(v)
    lim <- function(w, lo = NA_real_, hi = NA_real_, rule) {
        data.frame(
            channel = chan(w),
            measure = w,
            lo = lo,
            hi = hi,
            rule = rule,
            stringsAsFactors = FALSE
        )
    }
    cells <- rep(TRUE, n)
    l1 <- l2 <- NULL

    bead <- list(cut = NA_real_, mode = NA_real_)
    bx <- NULL
    if (!is.null(col("bead"))) {
        bx <- A(col("bead"))
        bead <- bead_cut(bx)
        if (is.finite(bead$cut)) {
            cells <- bx < bead$cut
            l1 <- lim(
                "bead",
                hi = inv(bead$cut),
                rule = "below the bead cluster"
            )
        }
    }
    is_bead <- !cells
    dna <- col("dna")
    pk <- NULL
    if (!is.null(dna)) {
        dna <- A(dna)
        pk <- dna_peak(dna[cells])
    }
    lo <- hi <- NA_real_
    if (!is.null(pk)) {
        lo <- density_valley(
            dna[cells],
            ceiling = pk$mode,
            prefer = "lowest",
            spike = -Inf
        )
        src <- "valley between debris and cells"
        if (!is.finite(lo)) {
            lo <- pk$mode - 3 * pk$sd_low
            src <- "cell peak - 3 SD"
        }
        cells <- cells & dna > lo
        l1 <- rbind(l1, lim("dna", lo = inv(lo), rule = src))
        hi <- pk$valley_above
        src <- "valley between singlets and doublets"
        if (!is.finite(hi)) {
            hi <- pk$mode + 3 * pk$sd_high
            src <- "cell peak + 3 SD"
        }
        l2 <- lim("dna", hi = inv(hi), rule = src)
    } else {
        warning(
            rd$sample_id,
            ": no DNA intercalator signal found (191Ir, 193Ir); debris and ",
            "doublets are NOT removed",
            call. = FALSE
        )
    }
    one <- if (is.finite(hi)) cells & dna < hi else cells
    ref <- one
    for (w in intersect(c("event_length", names(MASS_PULSE)), names(tc))) {
        x <- col(w)
        z <- if (w == "event_length") log(pmax(x, 1)) else x
        zr <- z[ref & is.finite(z)]
        if (length(zr) < 200L || length(unique(zr)) < 5L) {
            next
        }
        m <- stats::median(zr)
        side <- function(v) stats::median(v) / stats::qnorm(0.75)
        h <- m + k * side(zr[zr > m] - m)
        # A doublet is longer and fits a Gaussian worse, never better.
        l <- if (w %in% c("event_length", "residual")) {
            -Inf
        } else {
            m - k * side(m - zr[zr < m])
        }
        if (!is.finite(h)) {
            next
        }
        one <- one & is.finite(z) & z <= h & z >= l
        b <- if (w == "event_length") exp else identity
        l2 <- rbind(
            l2,
            lim(
                w,
                lo = if (is.finite(l)) b(l) else NA_real_,
                hi = b(h),
                rule = sprintf(
                    "singlets' median %s %g spreads",
                    if (is.finite(l)) "+/-" else "+",
                    k
                )
            )
        )
    }
    yl <- col("event_length")
    list(
        scatter = list(
            platform = "mass",
            fsc_lo = if (is.finite(lo)) lo else -Inf,
            fsc_hi = if (is.finite(hi)) hi else Inf,
            ssc_lo = -Inf,
            ssc_hi = Inf,
            mask = cells,
            limits = l1,
            fsc_log10 = if (is.null(dna)) rep(0, n) else dna,
            ssc_log10 = if (is.null(yl)) rep(0, n) else log10(pmax(yl, 1)),
            axis_labels = c("DNA, arcsinh(counts / 5)", "log10 event length"),
            bead = is_bead,
            bead_mode = bead$mode
        ),
        singlet = list(
            platform = "mass",
            lo = NA_real_,
            hi = NA_real_,
            ratio = NULL,
            mask = one,
            limits = l2,
            skipped = is.null(l2)
        )
    )
}

#' The cell and singlet gates of a file, for its platform
#'
#' The one place that chooses between light scatter and the DNA intercalator.
#' @param rd a list from [read_fcs_resolved()].
#' @param k see [derive_singlet_band()] and [mass_event_gates()].
#' @param autofix see [derive_scatter_gate()].
#' @param lineage_markers markers for the debris test where the panel has no
#'   CD45; see [scatter_debris_test()].
#' @param tf `function(marker)` returning that marker's values on the analysis
#'   scale, or NULL for the raw values.
#' @return list(scatter, singlet).
#' @keywords internal
cell_and_singlet_gates <- function(
    rd,
    k = 3,
    autofix = FALSE,
    lineage_markers = NULL,
    tf = NULL
) {
    if (identical(rd$platform, "mass")) {
        return(mass_event_gates(rd, k = k))
    }
    .c45 <- rd$marker_cols[match("CD45", toupper(names(rd$marker_cols)))]
    .lin <- intersect(lineage_markers, names(rd$marker_cols))
    .linx <- if (length(.lin)) {
        if (is.null(tf)) {
            rd$exprs[, unlist(rd$marker_cols[.lin]), drop = FALSE]
        } else {
            vapply(
                stats::setNames(.lin, .lin),
                function(m) as.numeric(tf(m)),
                numeric(nrow(rd$exprs))
            )
        }
    }
    if (!is.null(.linx)) {
        .linx <- matrix(
            .linx,
            nrow = nrow(rd$exprs),
            dimnames = list(NULL, .lin)
        )
    }
    .sat <- rd$scatter_saturated
    .any <- if (!is.null(.sat)) .sat$fsc | .sat$ssc
    # CD45 on the analysis scale where there is one: the debris test then also
    # compares the share of CD45+ events below and above the cut.
    sg <- derive_scatter_gate(
        rd$exprs,
        rd$scatter_cols,
        autofix = autofix,
        cd45 = if (!is.na(.c45)) {
            if (is.null(tf)) {
                rd$exprs[, .c45]
            } else {
                as.numeric(tf(names(.c45)))
            }
        },
        lineage = .linx,
        saturated = .any,
        cd45_on_scale = !is.na(.c45) && !is.null(tf)
    )
    # At the ceiling the FSC-H/FSC-A ratio has no meaning. The band is derived
    # from the other events, and an event saturated in FSC is not judged by it.
    if (is.null(.sat) || !any(.sat$fsc)) {
        return(list(
            scatter = sg,
            singlet = derive_singlet_band(
                rd$exprs,
                rd$scatter_cols,
                sg$mask,
                k = k
            )
        ))
    }
    sb <- derive_singlet_band(
        rd$exprs,
        rd$scatter_cols,
        sg$mask & !.sat$fsc,
        k = k
    )
    sb$mask <- sb$mask | (sg$mask & .sat$fsc)
    sb$unjudged <- .sat$fsc
    sb$n_saturated_unjudged <- sum(sg$mask & .sat$fsc)
    list(scatter = sg, singlet = sb)
}

#' How much the beads' signal changed during an acquisition
#'
#' @param x 140Ce counts of the bead events, in file order.
#' @param bins equal-count bins.
#' @return highest over lowest bin median; NA below 50 beads per bin.
#' @keywords internal
bead_drift <- function(x, bins = 10L) {
    if (length(x) < 50L * bins) {
        return(NA_real_)
    }
    m <- vapply(
        split(x, cut(seq_along(x), bins, labels = FALSE)),
        stats::median,
        numeric(1)
    )
    if (min(m) <= 0) NA_real_ else max(m) / min(m)
}

#' What the mass cytometry cleanup did to each file
#'
#' @param reads,gates named lists of reads and [apply_gate_hierarchy()] results.
#' @return list(samples, cuts): `samples` is `mass_events.csv`, `cuts` is
#'   `mass_cuts.csv`, one row per sample and cut.
#' @keywords internal
mass_event_tables <- function(reads, gates) {
    ids <- intersect(names(gates), names(reads))
    ids <- ids[vapply(
        reads[ids],
        function(r) identical(r$platform, "mass"),
        logical(1)
    )]
    if (!length(ids)) {
        return(NULL)
    }
    sm <- do.call(
        rbind,
        lapply(ids, function(s) {
            rd <- reads[[s]]
            sg <- gates[[s]]$scatter_gate
            sb <- gates[[s]]$singlet
            tc <- rd$technical
            n <- nrow(rd$exprs)
            bx <- if ("bead" %in% names(tc) && any(sg$bead)) {
                rd$exprs[sg$bead, tc[["bead"]]]
            } else {
                numeric(0)
            }
            high <- if (is.finite(sg$fsc_hi)) {
                sum(sg$mask & sg$fsc_log10 >= sg$fsc_hi)
            } else {
                0L
            }
            data.frame(
                sample_id = s,
                events = n,
                normalised = rd$normalised,
                bead_events = length(bx),
                pct_bead = round(100 * length(bx) / n, 3),
                bead_median = if (length(bx)) {
                    round(stats::median(bx), 1)
                } else {
                    NA_real_
                },
                bead_drift = round(bead_drift(bx), 3),
                cells = sum(sg$mask),
                pct_cells = round(100 * sum(sg$mask) / n, 2),
                dna_doublets = high,
                removed_by_pulse = sum(sg$mask) - high - sum(sb$mask),
                singlets = sum(sb$mask),
                pct_singlets_of_cells = round(
                    100 * sum(sb$mask) / max(1L, sum(sg$mask)),
                    2
                ),
                pulse_parameters = paste(
                    intersect(names(MASS_PULSE), names(tc)),
                    collapse = ";"
                ),
                stringsAsFactors = FALSE
            )
        })
    )
    cuts <- do.call(
        rbind,
        lapply(ids, function(s) {
            a <- gates[[s]]$scatter_gate$limits
            b <- gates[[s]]$singlet$limits
            rbind(
                if (!is.null(a)) cbind(sample_id = s, gate = "cells", a),
                if (!is.null(b)) cbind(sample_id = s, gate = "singlets", b)
            )
        })
    )
    list(samples = sm, cuts = cuts)
}

#' Stop on options that have no meaning for mass cytometry
#' @param opt parsed options.
#' @return invisibly, `TRUE`; an error when such an option was given.
#' @keywords internal
check_mass_options <- function(opt) {
    bad <- c(
        single_stains = "--single-stains",
        raw_files = "--raw-files",
        calibration_beads = "--calibration-beads",
        reference_spectra = "--reference-spectra"
    )
    bad <- bad[vapply(
        names(bad),
        function(k) !is.null(opt[[k, exact = TRUE]]),
        logical(1)
    )]
    if (isTRUE(opt$per_marker_cofactor)) {
        bad <- c(bad, "--per-marker-cofactor")
    }
    if (isTRUE(opt$compute_spillover)) {
        bad <- c(bad, "--compute-spillover")
    }
    if (isTRUE(opt$peacoqc)) {
        bad <- c(bad, "--peacoqc")
    }
    if (identical(opt$transform, "logicle")) {
        bad <- c(bad, "--transform logicle")
    }
    if (length(bad)) {
        stop(
            "--platform mass cannot be combined with ",
            paste(bad, collapse = ", "),
            ": these describe fluorescence",
            call. = FALSE
        )
    }
    invisible(TRUE)
}
