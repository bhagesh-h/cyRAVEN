# SECTION 1 -- FCS READING AND MARKER RESOLUTION
# =============================================================================

#' Do these marker symbols match any ignore pattern
#'
#' Each pattern is matched as a whole name, case-insensitively. A pattern
#' containing `*` is treated as a glob, so `*AF color*` catches all three
#' autofluorescence channels while `CD16` matches CD16 and not CD161. Whole-name
#' matching is the point: substring matching would silently drop markers nobody
#' named.
#'
#' @param sym Character vector of resolved marker symbols.
#' @param patterns Character vector of patterns, or NULL.
#' @return Logical vector the length of `sym`.
#' @keywords internal
ignore_channel_match <- function(sym, patterns) {
  hit <- rep(FALSE, length(sym))
  if (!length(patterns)) return(hit)
  for (p in patterns) {
    p <- trimws(p)
    if (!nzchar(p)) next
    if (grepl("*", p, fixed = TRUE)) {
      esc <- gsub("([][{}()+.^$|\\\\?])", "\\\\\\1", p)
      hit <- hit | grepl(paste0("^", gsub("\\*", ".*", esc), "$"), sym,
                         ignore.case = TRUE)
    } else {
      hit <- hit | (tolower(sym) == tolower(p))
    }
  }
  hit
}

#' Read one FCS file and resolve marker symbols
#'
#' WHY marker symbols, not channel names: detector/channel names are
#' instrument-specific and `alter.names = TRUE` mangles them (e.g. `[[RB613]]-A`
#' becomes `X..RB613...A`). The biological identity lives in $PnS, which on this
#' instrument reads "CD45 : SparkUV-387 - Area" -- the symbol is the text before
#' " : ". Building an embedding on channel names (as the original template did)
#' means no marker identity ever reaches the analysis.
#'
#' Note: FCS files larger than 99,999,999 bytes cannot express their data offset
#' in the 8-character HEADER field and write 0 there; the true offsets live in
#' the $BEGINDATA/$ENDDATA keywords. flowCore handles this fallback internally.
#'
#' LOG-AMPLIFIED DATA ARE LINEARISED. An analog instrument with log amplifiers
#' writes integer channel numbers on a log scale and says so in `$PnE`. Every
#' transform this package applies assumes linear intensities, so those channels
#' are converted first, exactly as flowCore's own default does: see
#' [linearise_channels()].
#'
#' SATURATED EVENTS ARE REMOVED. A saturated event at the top of a channel's
#' range has no true value in that channel, so it is dropped, as flowAI and
#' PeacoQC's `RemoveMargins()` do. Values that spread on continuously above a
#' declared range that is too low are measurements and are kept. See
#' [margin_events()] for how the two are told apart, and `margins = "cap"` for
#' the earlier behaviour.
#'
#' @param path File path.
#' @param sample_id The sample id.
#' @param max_events The max events. Default `0L`.
#' @param ignore_channels Character vector of marker names to drop before the
#'   panel fingerprint is taken, or NULL. Names match whole and
#'   case-insensitively; a name containing `*` is treated as a glob.
#' @param keep_af autofluorescence channels the configuration names. These stay
#'   markers; every other one is set aside, see [is_autofluorescence_channel()].
#' @param margins `"remove"` (default) drops every saturated event of a marker
#'   or scatter channel ([margin_events()]); `"cap"` keeps every event and sets
#'   each value above the declared range to it instead, which is what earlier
#'   versions did.
#' @param platform `"fluorescence"`, or `"mass"` for mass cytometry: markers are
#'   then the isotope channels with a target ([resolve_mass_channels()]), no
#'   event counts as saturated, and `technical` names the DNA, bead, event-length
#'   and Gaussian-parameter columns.
#' @param scatter_saturated_keep keep events saturated in scatter alone
#'   (default TRUE); FALSE removes them with the rest, as before.
#' @return list(exprs, marker_cols, scatter_cols, af_cols, channel_names, descs,
#'   keywords, channel_range, margin, n_events, n_events_file, subsampled,
#'   file, sample_id, scatter_saturated: NULL or list(fsc, ssc) of logical per
#'   kept event, saturated in a forward or side scatter channel)
#' @examples
#' set.seed(1)
#' paths <- simulate_cohort(tempfile("cohort"), n_donors = 2, n_cells = 500)
#' rd <- read_fcs_resolved(list.files(paths$fcs, full.names = TRUE)[1])
#' rd$marker_cols
#' rd$n_events
#' @export
read_fcs_resolved <- function(path, sample_id = NULL, max_events = 0L,
                              ignore_channels = NULL, keep_af = character(0),
                              margins = c("remove", "cap"),
                              platform = c("fluorescence", "mass"),
                              scatter_saturated_keep = TRUE) {
  margins <- match.arg(margins)
  platform <- match.arg(platform)
  mass <- identical(platform, "mass")
  # Bound the events read per file when asked.
  #
  # WHY EVENLY SPACED rather than the first N: acquisition order is time order,
  # and a flow run drifts -- the first 200k events of an 890k-event file are the
  # first minutes of acquisition, with their own fluidics settling and their own
  # sheath temperature. Thresholds derived from that slice are not thresholds for
  # the file. Taking every k-th event spans the whole run instead. Read the
  # header only first, so the decision costs nothing on small files.
  # WHY read the whole file then subsample in memory, rather than passing the
  # indices to read.FCS: read.FCS's which.lines path seeks to each requested
  # event individually. For ~10^5 scattered indices in a 10^6-event file that is
  # minutes per file -- 14 minutes was observed on a 75 MB file -- while reading the
  # same file contiguously takes seconds. The transient cost is one full matrix in
  # memory (a 10^6 x 21 double matrix is ~170 MB), which is released as soon as the
  # subsample is taken, so peak memory is bounded by the subsample, not the file.
  # truncate_max_range = FALSE, and the clamping done afterwards by
  # clamp_to_declared_range(), which can tell a stray value from a wrong $PnR.
  ff <- flowCore::read.FCS(path, transformation = FALSE, truncate_max_range = FALSE,
                 alter.names = TRUE)
  n_read_full <- nrow(flowCore::exprs(ff))
  # Each kept event's position in the FILE (1-based), carried through every row
  # this function or the pipeline later removes. Anything indexed by another
  # tool -- a label table, a manual gate export -- refers to this numbering,
  # not to the row of the matrix after subsampling and cleaning.
  file_event <- seq_len(n_read_full)
  # The same positions before margin removal, NULL when the whole file was read.
  # Kept so --export-filtered-fcs can say at which step an event was removed.
  file_event_read <- NULL
  subsampled <- FALSE
  if (max_events > 0L && n_read_full > max_events) {
    keep_rows <- unique(round(seq(1L, n_read_full, length.out = max_events)))
    ff <- ff[keep_rows, ]
    file_event <- keep_rows
    file_event_read <- as.integer(keep_rows)
    subsampled <- TRUE
  }
  pd <- flowCore::pData(flowCore::parameters(ff))
  desc <- as.character(pd$desc)
  nm   <- as.character(pd$name)
  kw   <- flowCore::keyword(ff)
  feat_kw <- vapply(seq_along(nm), function(i)
    as.character(kw[[paste0("$P", i, "FEATURE")]] %||% NA_character_)[1], "")
  if (!mass) stop_if_mass_cytometry(nm, desc, kw, basename(path))
  rc <- if (mass) resolve_mass_channels(nm, desc, keep = keep_af, ignore = ignore_channels) else
    resolve_channels(nm, desc, features = feat_kw)
  if (mass && !length(rc$markers))
    stop(basename(path), ": no channel names a marker. --list-channels --platform mass ",
         "shows what each one was read as", call. = FALSE)
  marker_cols <- rc$markers; sc_cols <- rc$scatter
  # Pulse height and pulse area are not the same measurement: height
  # understates a bright wide event, so a cut on one is not interchangeable
  # with a cut on the other. Said whenever a marker had to come from height.
  if (length(rc$height_markers))
    log_msg("  pulse HEIGHT used for ", length(rc$height_markers), " marker(s) ",
            "whose detector records no area: ",
            paste(utils::head(rc$height_markers, 8L), collapse = ", "),
            if (length(rc$height_markers) > 8L) ", ..." else "",
            ". Their cuts are not comparable with an area acquisition of the ",
            "same panel")

  # WHY DROPPING A CHANNEL HERE MATTERS MORE THAN IT LOOKS. The panel
  # fingerprint is the sorted set of marker names, so a channel present in some
  # files and absent in others splits one cohort into several panels, each with
  # its own cofactor, its own embedding and its own thresholds. Autofluorescence
  # channels extracted during spectral unmixing do exactly this: they are not
  # stains, they vary in number between acquisitions, and left in they can turn
  # twelve comparable files into seven incomparable panels. Removing them before
  # the fingerprint is taken is what makes the cohort one cohort again.
  # Set aside without being asked, for that reason. Their values stay readable
  # through `af_cols`, for autofluorescence_qc(). A channel the configuration
  # names is a decision and stays a marker.
  af <- is_autofluorescence_channel(names(marker_cols)) |
    is_autofluorescence_channel(nm[unlist(marker_cols)])
  af_cols <- marker_cols[af]
  # AutoSpectral's "AF Index" is a category with no pulse area, so it is not
  # among the channels resolved above.
  .afn <- ifelse(is.na(desc) | !nzchar(desc), nm, desc)
  .idx <- setdiff(which(is_af_index(.afn) & is_autofluorescence_channel(.afn)), af_cols)
  af_cols <- c(af_cols, stats::setNames(.idx, .afn[.idx]))
  marker_cols <- marker_cols[!(af & !names(marker_cols) %in% keep_af)]
  if (length(ignore_channels)) {
    drop <- ignore_channel_match(names(marker_cols), ignore_channels)
    if (any(drop)) marker_cols <- marker_cols[!drop]
  }

  lin <- linearise_channels(flowCore::exprs(ff), kw, label = basename(path))
  ex <- lin$exprs
  # Ion counts run to hundreds or thousands; nothing above 20 in any channel
  # is the arcsinh of them, and a second arcsinh would flatten every marker.
  if (mass && max(ex[, unname(marker_cols)], na.rm = TRUE) < 20)
    stop(basename(path), ": no marker value reaches 20, so these look like arcsinh-",
         "transformed values and not ion counts. Export the counts", call. = FALSE)
  # Judged on the channels the analysis reads, and nowhere else: an event
  # saturating a width or autofluorescence channel nobody uses is a cell.
  # $PnR of a mass cytometry file is the largest count written, not a limit of
  # the detector, so no event there is saturated.
  used <- if (mass) integer(0) else unique(c(unname(marker_cols), unname(sc_cols)))
  mg <- margin_events(ex, lin$scale, used, label = basename(path),
                      scatter = if (mass) integer(0) else unname(sc_cols))
  removed <- NULL; sc_sat <- NULL; n_sc_kept <- 0L
  if (identical(margins, "remove")) {
    # EVENTS SATURATED IN SCATTER ALONE ARE KEPT. They are the largest and most
    # granular cells, and their fluorescence is on scale: removing them took
    # 85% of the alveolar macrophages and 80% of the eosinophils out of a mouse
    # lung (30% of its events saturate SSC-A), and 26% of the CD41-bright
    # events out of a bone-marrow culture. The scatter gate keeps them above
    # its window, as a hand-drawn gate open at the top does, and the singlet
    # gate does not judge an event saturated in FSC (derive_scatter_gate(),
    # cell_and_singlet_gates()). Events saturated in a fluorescence channel
    # have no value there and are removed.
    drop <- if (is.null(scatter_saturated_keep) || isTRUE(scatter_saturated_keep))
      mg$fluorescence else mg$event
    n_sc_kept <- sum(mg$event & !drop)
    if (any(drop)) {
      # A sample of the removed events, so the pipeline can say which cells
      # they were once the cuts are known (margin_composition.csv).
      ri <- which(drop)
      if (length(ri) > 50000L) ri <- ri[round(seq(1, length(ri), length.out = 50000L))]
      removed <- ex[ri, , drop = FALSE]
    }
    if (n_sc_kept) {
      sc_nm <- names(sc_cols)[match(names(mg$scatter_by), colnames(ex)[sc_cols])]
      sc_sat <- list(fsc = Reduce(`|`, c(list(rep(FALSE, nrow(ex))),
                                         mg$scatter_by[startsWith(sc_nm, "FSC")])),
                     ssc = Reduce(`|`, c(list(rep(FALSE, nrow(ex))),
                                         mg$scatter_by[!startsWith(sc_nm, "FSC")])))
      sc_sat <- lapply(sc_sat, function(v) v[!drop])
      log_msg("  ", basename(path), ": ", n_sc_kept, " event(s) saturated in scatter only ",
              "kept; their fluorescence is on scale")
    }
    if (any(drop)) {
      ex <- ex[!drop, , drop = FALSE]
      file_event <- file_event[!drop]
    }
  } else {
    ex <- clamp_to_declared_range(ex, lin$scale, used, label = basename(path))
  }
  # n_events is what was READ and kept (the denominator of every downstream
  # percentage); n_events_file is what the file claims. They differ under
  # --max-events-per-file and by the saturated events removed.
  n_file <- suppressWarnings(as.integer(kw$`$TOT`))
  list(exprs = ex, marker_cols = marker_cols, scatter_cols = sc_cols, af_cols = af_cols,
       platform = platform, technical = if (mass) rc$technical,
       # from the header: read.FCS() replaces the file name the instrument wrote
       normalised = if (mass) mass_normalised(flowCore::read.FCSheader(path)[[1]]),
       channel_names = nm, descs = desc, keywords = kw,
       # The top of each channel's range in the units `exprs` now holds: the
       # declared $PnR for a linear channel, f2 * 10^f1 for a linearised log
       # channel, NA where the file's keywords cannot be trusted for it. The
       # logicle transform takes its top of scale from here.
       channel_range = setNames(lin$scale$range, nm),
       channel_scale = lin$scale,
       margin_removed = removed,
       scatter_saturated = sc_sat,
       margin = list(n = if (identical(margins, "remove")) mg$n - n_sc_kept else 0L,
                     n_scatter_kept = n_sc_kept,
                     n_at_margin = mg$n, by_channel = mg$by_channel,
                     n_above_range = mg$n_above, above_range = mg$above,
                     handling = margins),
       n_events = nrow(ex),
       file_event = as.integer(file_event),
       file_event_margins = as.integer(file_event),
       file_event_read = file_event_read,
       n_events_read = if (is.null(file_event_read)) n_read_full else length(file_event_read),
       n_events_file = if (is.finite(n_file)) n_file else n_read_full,
       subsampled = subsampled, file = basename(path),
       sample_id = sample_id %||% derive_sample_id(basename(path), kw))
}

#' Which pulse feature each channel records
#'
#' FCS 3.2 states it in `$PnFEATURE` (Area, Height or Width). Older files say
#' it only through the channel name, by the `-A`/`-H`/`-W` suffix every
#' acquisition package writes, or through a `$PnS` ending in "- Area" as some
#' spectral instruments write it. The keyword wins where it is present.
#'
#' @param nm `$PnN` values, as read (`alter.names` applied).
#' @param desc `$PnS` values.
#' @param features `$PnFEATURE` values, `NA` where absent. Default none.
#' @return character vector of `"A"`, `"H"`, `"W"` or `NA`.
#' @keywords internal
pulse_feature <- function(nm, desc, features = NULL) {
  desc <- as.character(desc); desc[is.na(desc)] <- ""
  f <- rep(NA_character_, length(nm))
  f[grepl("(^|[^A-Za-z])W$|Width$", nm) | grepl("- Width$", desc)] <- "W"
  f[grepl("(^|[^A-Za-z])H$|Height$", nm) | grepl("- Height$", desc)] <- "H"
  f[grepl("(^|[^A-Za-z])A$|Area$", nm) | grepl("- Area$", desc)] <- "A"
  if (!is.null(features)) {
    k <- toupper(substr(trimws(as.character(features)), 1L, 1L))
    use <- !is.na(k) & k %in% c("A", "H", "W")
    f[use] <- k[use]
  }
  f
}

#' The detector a channel belongs to, with its pulse-feature suffix removed
#'
#' `FL1.A` and `FL1.H` are two measurements of one detector, and so is the pair
#' `X..RB613...A` / `X..RB613...H` that `alter.names` makes of a spectral
#' channel. Stripping the suffix gives the key the two share.
#'
#' @param nm `$PnN` values, as read.
#' @return character vector.
#' @keywords internal
detector_of <- function(nm)
  sub("([^A-Za-z])?(A|H|W|Area|Height|Width)$", "", as.character(nm))

#' Decide which channels are markers and which are scatter
#'
#' ONE CHANNEL PER DETECTOR: area where the detector records it, height where
#' it records only height, width never. Area is preferred because it is the
#' integrated signal, and one channel per detector because a marker recorded as
#' both area and height would otherwise be counted twice in the embedding.
#'
#' The choice is made per detector, not per file. A file with area for one
#' detector and height for the others, which is how flowCore's FACSCalibur
#' example and many clinical archives look, used to keep the one area channel
#' and silently drop every height-only marker. FCS 3.2 records the feature per
#' parameter in `$PnFEATURE` for this reason (Spidlen et al. 2021).
#'
#' @param nm `$PnN` values, as read.
#' @param desc `$PnS` values.
#' @param features `$PnFEATURE` values, or NULL.
#' @return list(markers = named integer, marker symbol -> column; scatter =
#'   named integer keyed `FSC-A`, `FSC-H`, `SSC-A`, `SSC-H`; height_markers =
#'   markers taken from pulse height; height_only = TRUE when every marker was)
#' @keywords internal
resolve_channels <- function(nm, desc, features = NULL) {
  nm <- as.character(nm); desc <- as.character(desc)
  sym <- marker_symbol(desc, nm)
  feat <- pulse_feature(nm, desc, features)
  # scatter channels are kept separately for gating, keyed by a canonical name
  scatter <- c(`FSC-A` = "FSC.*A(rea)?$", `FSC-H` = "FSC.*H(eight)?$",
               `SSC-A` = "SSC.*A(rea)?$", `SSC-H` = "SSC.*H(eight)?$")
  sc_cols <- integer(0)
  for (k in names(scatter)) {
    hit <- which(grepl(scatter[[k]], nm) | grepl(scatter[[k]], desc))
    if (length(hit)) sc_cols[k] <- hit[1]
  }
  # The scatter gate is defined on area. Where the file has only height, the
  # height channel stands in for it, under the same caveat as a height marker.
  for (k in c("FSC", "SSC"))
    if (!paste0(k, "-A") %in% names(sc_cols) && paste0(k, "-H") %in% names(sc_cols))
      sc_cols[paste0(k, "-A")] <- sc_cols[[paste0(k, "-H")]]

  fluor <- !grepl("^FSC|^SSC|^Time|Time.Stamp", nm, ignore.case = TRUE) &
           !grepl("^FSC|^SSC|^Time", sym, ignore.case = TRUE) &
           feat %in% c("A", "H")
  det <- detector_of(nm)
  named <- !is.na(desc) & nzchar(trimws(sub(" : .*$", "", desc)))
  keep <- integer(0)
  for (d in unique(det[fluor])) {
    i <- which(fluor & det == d)
    pick <- i[feat[i] == "A"]
    if (!length(pick)) pick <- i[feat[i] == "H"]
    pick <- pick[1L]
    # Both channels of a detector measure the same stain. Where only one of
    # them carries it in $PnS, the chosen channel takes that name rather than
    # falling back to its detector name.
    if (!named[pick] && any(named[i])) sym[pick] <- sym[i[named[i]][1L]]
    keep <- c(keep, pick)
  }
  keep <- sort(keep)
  marker_cols <- setNames(keep, sym[keep])
  # collapse duplicate symbols to the first occurrence
  dup <- duplicated(names(marker_cols))
  marker_cols <- marker_cols[!dup]
  hm <- names(marker_cols)[feat[marker_cols] == "H"]
  list(markers = marker_cols, scatter = sc_cols, height_markers = hm,
       height_only = length(marker_cols) > 0L && length(hm) == length(marker_cols))
}

#' Stop when mass cytometry files are read as fluorescence
#'
#' A CyTOF file has no scatter and carries ion counts and calibration beads, so
#' the fluorescence path would run on it far enough to produce numbers before
#' failing at the scatter gate. See [is_mass_cytometry()] for how it is
#' recognised.
#'
#' @param nm,desc `$PnN` and `$PnS` values.
#' @param kw keyword list.
#' @param label file name for the message.
#' @return `invisible(FALSE)`, or an error.
#' @keywords internal
stop_if_mass_cytometry <- function(nm, desc, kw, label = "") {
  m <- is_mass_cytometry(nm, kw)
  if (!m) return(invisible(FALSE))
  cyt <- as.character(kw[["$CYT"]] %||% "")[1]
  stop(label, ": this looks like MASS CYTOMETRY data (",
       if (nzchar(cyt)) paste0("$CYT '", cyt, "', ") else "",
       attr(m, "isotopes"), " isotope channel(s)). Pass --platform mass to analyse it ",
       "as such; the files must be bead-normalised first. See ",
       "vignette('advanced').", call. = FALSE)
}

#' Put every channel on a linear scale and find the top of its range
#'
#' WHY. An analog instrument with log amplifiers (a FACSCalibur, for one) stores
#' integer channel numbers 0 to `$PnR` - 1 on a log scale, and `$PnE f1,f2`
#' declares it: f1 decades, offset f2. Every transform this package fits assumes
#' linear intensity, so an arcsinh or logicle laid over channel numbers puts a
#' log on top of a log and moves every valley. FCS 3.1 allows log storage only
#' for integer data (Spidlen et al. 2010).
#'
#' WHAT. Integer channels with f1 > 0 are converted to f2 * 10^(f1 * x / `$PnR`),
#' with f2 = 0 read as 1, which is exactly what flowCore's
#' `read.FCS(transformation = "linearize")` computes. Their range becomes
#' f2 * 10^f1.
#'
#' FLOATING-POINT DATA WITH A NON-ZERO `$PnE` breaks the standard, and the values
#' are not converted, because flowCore does not convert them either and nothing
#' says what scale they are on. flowCore's own GvHD example, written back out
#' with `write.FCS()`, is like this: linear floats up to 10,000 under the
#' FACSCalibur keywords `$PnE 4,0` and `$PnR 1024`. The `$PnR` of such a channel
#' describes the original channel numbers rather than the stored values, so it
#' is not used as the channel's range. Capping those values at 1024 is what put
#' a pile of identical values in the middle of the demo cohort's CD45 data.
#'
#' @param ex Expression matrix, events x channels, in file order.
#' @param kw FCS keywords.
#' @param label File name for the log line.
#' @return list(exprs, scale), `scale` a data.frame with one row per channel:
#'   `f1`, `f2`, `stored` ("linear", "log, linearised" or "log declared on
#'   floats, used as stored"), `range` (top of scale in the units now held, or
#'   NA), `margin_at` (the value at and above which an event is at the
#'   margin, or NA) and `integer` (whether the file stores integers).
#' @keywords internal
linearise_channels <- function(ex, kw, label = "") {
  n <- ncol(ex)
  dt <- toupper(trimws(as.character(kw[["$DATATYPE"]] %||% "")[1]))
  sc <- data.frame(channel = colnames(ex), f1 = 0, f2 = 0, stored = "linear",
                   range = NA_real_, margin_at = NA_real_,
                   integer = identical(dt, "I"), stringsAsFactors = FALSE)
  for (i in seq_len(n)) {
    pnr <- suppressWarnings(as.numeric(kw[[paste0("$P", i, "R")]] %||% NA)[1])
    pne <- suppressWarnings(as.numeric(strsplit(
      as.character(kw[[paste0("$P", i, "E")]] %||% "0,0")[1], ",", fixed = TRUE)[[1]]))
    f1 <- if (length(pne) >= 1L && is.finite(pne[1])) pne[1] else 0
    f2 <- if (length(pne) >= 2L && is.finite(pne[2])) pne[2] else 0
    sc$f1[i] <- f1; sc$f2[i] <- f2
    ok_r <- is.finite(pnr) && pnr > 0
    if (f1 > 0) {
      if (identical(dt, "I") && ok_r) {
        g <- if (f2 == 0) 1 else f2
        ex[, i] <- g * 10^(f1 * ex[, i] / pnr)
        sc$stored[i] <- "log, linearised"
        sc$range[i] <- g * 10^f1
        # The highest channel number, pnr - 1, is the saturated one.
        sc$margin_at[i] <- g * 10^(f1 * (pnr - 1) / pnr)
      } else {
        sc$stored[i] <- "log declared on floats, used as stored"
      }
    } else if (ok_r) {
      sc$range[i] <- pnr
      # Integer data top out at the highest channel number, pnr - 1, and a
      # digitising instrument writing floats saturates at the same value
      # (262,143 under a declared 262,144).
      sc$margin_at[i] <- pnr - 1
    }
  }
  bad <- sc$stored == "log declared on floats, used as stored"
  if (any(bad))
    log_msg("  ", label, ": $PnE declares log amplification on ", sum(bad),
            " floating-point channel(s) (", paste(utils::head(sc$channel[bad], 6L),
                                                  collapse = ", "),
            "), which FCS 3.1 does not allow. The values are used as stored, ",
            "as linear, and their $PnR is not taken as their range. If they are ",
            "log-scaled channel numbers, convert the files before analysis")
  lc <- sc$stored == "log, linearised"
  if (any(lc))
    log_msg("  ", label, ": ", sum(lc), " log-amplified channel(s) linearised ",
            "from $PnE (", paste(utils::head(sc$channel[lc], 6L), collapse = ", "), ")")
  list(exprs = ex, scale = sc)
}

#' Find the saturated events at the top of a channel's range
#'
#' WHAT: an event is saturated (a margin event) when, in any of the channels
#' `used`, it is at or above that channel's highest value (`margin_at` from
#' [linearise_channels()]) AND one of these holds:
#'
#' * the data are integers (`$DATATYPE I`, or a linearised log channel), which
#'   cannot hold a value above the highest channel number, so every event there
#'   was clipped;
#' * it is one of a pile of identical values at or above the top: at least
#'   `pile_min` events, or `pile_frac` of the file if more, sharing one value.
#'   That pile is what a clipping digitiser writes;
#' * it lies more than `stray_gap` times above the next value below it in the
#'   channel: an isolated value far beyond the rest of the data, such as the
#'   6.8e8 found under a declared 262,144 on one cohort, which is not a
#'   measurement at all;
#' * the channel's data do not reach the top: the band from half the top to
#'   the top holds fewer than `pile_min` events, or fewer than `cont_frac` times
#'   the events of both neighbouring octaves (a quarter to half the top, and
#'   the top to twice it). The values above the top are then not the
#'   continuation of the data below it. A digital instrument that writes the
#'   area of a clipped pulse does this: on one conventional cohort about 2,000
#'   events per file were above the top in ten or more channels at once, at
#'   1.3 to 50 times the top and no two alike, while the cells below the top
#'   stopped at half of it.
#'
#' Any other value above the top of a floating-point channel is kept. Those
#' values carry on from dense data just below the top, which a saturated
#' detector does not produce: the channel measured them, and the declared range
#' (`$PnR`) is lower than what the instrument recorded. They are counted per
#' channel in `above`, and a channel with more than `warn_frac` of its events
#' there is named in a warning about the file's header.
#'
#' WHY SATURATED EVENTS ARE REMOVED RATHER THAN KEPT. A saturated event has no
#' true value in the saturated channel: it is somewhere above the top, by an
#' unknown amount. flowAI removes "margin events in the upper limit of the
#' dynamic range" (Monaco et al. 2016) and PeacoQC's `RemoveMargins()` does the
#' same (Emmaneel et al. 2022). Capping them instead, which flowCore's
#' `read.FCS()` and earlier versions of this package did, keeps the event and
#' invents a value for it.
#'
#' WHY NOT EVERY VALUE ABOVE `$PnR`. Both tools judge against the declared
#' range, so a header that declares too little removes cells. On a 30-file
#' spectral cohort, files from one instrument declared SSC-A ranges from 16,384 to
#' 524,288; in the file declaring 16,384, 8.8% of events lay above it, up to
#' 469,932, with no more than three events sharing any value. Those were the
#' file's largest cells, and removing them moved its scatter gate. Across the 30
#' files no used channel had a pile at its top (at most eight events sharing
#' a value); the rule removes 0.001% to 0.01% of each file and keeps the rest.
#' On the conventional cohort it removes 0.07% to 1.3% of each file, as the
#' rule by `$PnR` alone did, and keeps at most 0.2%.
#'
#' @param ex Expression matrix, linear units.
#' @param scale The `scale` table from [linearise_channels()].
#' @param used Column indices judged: the marker and scatter channels.
#' @param warn_frac Warn when more than this fraction of events is removed, or
#'   is above a channel's declared range and kept. Default `0.01`.
#' @param pile_min,pile_frac The smallest pile of identical values read as
#'   saturation: `max(pile_min, ceiling(pile_frac * nrow(ex)))` events. Defaults
#'   `10` and `1e-4`.
#' @param stray_gap A value above the top this many times the next value below
#'   it is a stray. Default `10`.
#' @param cont_frac The values above the top continue the data unless the
#'   band from half the top to the top holds less than this fraction of each
#'   neighbouring octave. Default `0.25`.
#' @param label File name for the log line.
#' @param scatter Column indices of the scatter channels among `used`. An
#'   event saturated in scatter alone is a large or granular cell whose
#'   fluorescence is on scale: it is reported in `scatter_only` and the caller
#'   may keep it (see [read_fcs_resolved()]).
#' @param scatter_warn_frac Warn about events saturated in scatter only when
#'   they are more than this fraction of the file. Default `0.10`. They are
#'   kept, so a few percent (granular cells at the top of SSC) is only logged:
#'   on the open data it was at most 6.8% of a file in 64 files of three sets
#'   (one WARNING per single-stain control before), against 28-50% in the
#'   lung and brain digests of a fourth, where the scatter voltages were set
#'   too high for the cells.
#' @return list(event = logical per event saturated in any judged channel, n =
#'   count, by_channel = named integer count per judged channel with any,
#'   fluorescence = logical per event saturated in a channel other than
#'   scatter, scatter_only = logical per event saturated in scatter alone,
#'   scatter_by = named list of logical per scatter channel with any, above =
#'   named integer count kept above the declared range per channel with any,
#'   n_above = events kept above the declared range of at least one channel)
#' @keywords internal
margin_events <- function(ex, scale, used, warn_frac = 0.01, pile_min = 10L,
                          pile_frac = 1e-4, stray_gap = 10, cont_frac = 0.25,
                          label = "", scatter = integer(0), scatter_warn_frac = 0.10) {
  hit <- rep(FALSE, nrow(ex)); by <- integer(0)
  hit_fl <- rep(FALSE, nrow(ex)); sc_by <- list()
  kept_by <- list()
  pile_n <- max(pile_min, ceiling(pile_frac * nrow(ex)))
  int_data <- if (is.null(scale$integer)) rep(FALSE, nrow(scale)) else scale$integer
  for (i in intersect(used, seq_len(ncol(ex)))) {
    top <- scale$margin_at[i]
    if (!is.finite(top)) next
    x <- ex[, i]
    over <- !is.na(x) & x >= top
    if (!any(over)) next
    if (isTRUE(int_data[i]) || identical(scale$stored[i], "log, linearised")) {
      sat <- over
    } else {
      tab <- table(x[over])
      piled <- as.numeric(names(tab)[tab >= pile_n])
      sat <- over & x %in% piled
      # Isolated values: the first value above the top that is more than
      # stray_gap times the value below it in the sorted channel, and all above.
      s <- sort(x[is.finite(x) & x > 0])
      k <- which(s >= top)
      if (length(k)) {
        r <- s[k] / s[pmax(k - 1L, 1L)]
        r[k == 1L] <- 1
        jump <- which(r > stray_gap)
        if (length(jump)) sat <- sat | (over & x >= s[k[jump[1]]])
      }
      # Data that stop short of the top: what lies above it is not their tail.
      # The octave below the top is compared with its two neighbours, not with
      # everything above the top: a bright population can run on for several
      # octaves past a declared range that is too low, and against its whole
      # count the band looked thin although the data ran straight through it
      # (CD5 on a spectral FlowJo export: 11,365, 23,266 and 42,127 events in
      # the octaves below, at and above a declared 100,000; 35% of the file,
      # nearly all T cells, was removed). Data that stop short leave the band
      # nearly empty against the octave below it.
      n_band <- sum(!is.na(x) & x >= top / 2 & x < top)
      n_prev <- sum(!is.na(x) & x >= top / 4 & x < top / 2)
      n_next <- sum(!is.na(x) & x >= top & x < 2 * top)
      if (n_band < pile_min ||
          (n_band < cont_frac * n_prev && n_band < cont_frac * n_next)) sat <- over
    }
    if (any(sat)) {
      by[colnames(ex)[i]] <- sum(sat)
      hit <- hit | sat
      if (i %in% scatter) sc_by[[colnames(ex)[i]]] <- sat else hit_fl <- hit_fl | sat
    }
    if (any(over & !sat)) kept_by[[colnames(ex)[i]]] <- over & !sat
  }
  # Kept means kept: an event removed for another channel is not counted here.
  above <- vapply(kept_by, function(k) sum(k & !hit), integer(1))
  above <- above[above > 0L]
  kept <- if (length(kept_by)) Reduce(`|`, kept_by) & !hit else rep(FALSE, nrow(ex))
  n <- sum(hit)
  sc_only <- hit & !hit_fl
  if (n && nrow(ex)) {
    frac <- n / nrow(ex)
    log_msg("  ", label, ": ", n, " saturated event(s) (", signif(100 * frac, 2),
            "%) at the top of the range of ", length(by), " channel(s)",
            if (any(sc_only)) paste0(", ", sum(sc_only), " of them in scatter only"))
    if (sum(hit_fl) / nrow(ex) > warn_frac || sum(sc_only) / nrow(ex) > scatter_warn_frac)
      log_msg("  WARNING ", label, ": ",
              if (sum(hit_fl) / nrow(ex) > warn_frac)
                paste0("more than ", 100 * warn_frac, "% of events are saturated in a ",
                       "fluorescence channel")
              else paste0(signif(100 * sum(sc_only) / nrow(ex), 2), "% of events are ",
                          "saturated in scatter"),
              " (", paste(sprintf("%s %d", names(by), by), collapse = ", "),
              "). Check the detector voltages, and whether the file's declared range ",
              "($PnR) is lower than the data")
  }
  if (length(above) && nrow(ex)) {
    log_msg("  ", label, ": ", sum(kept), " event(s) above the declared range of ",
            length(above), " channel(s), spread on continuously from the data ",
            "below it: kept as measured")
    many <- above[above > warn_frac * nrow(ex)]
    if (length(many))
      log_msg("  WARNING ", label, ": the declared range ($PnR) is below more than ",
              100 * warn_frac, "% of the events in ",
              paste(sprintf("%s (%.1f%%)", names(many), 100 * many / nrow(ex)),
                    collapse = ", "),
              ". These are not saturated and are kept; the file's header declares ",
              "less than the instrument recorded")
  }
  list(event = hit, n = n, by_channel = by, fluorescence = hit_fl, scatter_only = sc_only,
       scatter_by = sc_by, above = above, n_above = sum(kept))
}

#' Count the events below a channel's lower limit, by flowAI's rule
#'
#' flowAI removes "outliers in the lower limit" of the dynamic range (Monaco et
#' al. 2016): among a channel's negative values, those at or below their median
#' minus 3.5 * `mad()` / 0.6745, which with R's `mad()`, already scaled by
#' 1.4826, is 5.2 robust SDs. PeacoQC's `RemoveMargins()` removes events at the
#' channel's minimum instead (Emmaneel et al. 2022).
#'
#' COUNTED, NOT REMOVED. In compensated data a channel's most negative values
#' are mostly spreading: cells bright in a channel that spills into this one,
#' correctly centred and widely spread. Simulated with 10% of cells bright in a
#' source that widens the receiver five-fold, the rule removed 2% of events, every
#' one of them bright in the source, and took that population from 10.0% to
#' 8.1%. Removing them would bias the frequencies this package reports; the
#' count shows a lower tail the analyst should look at, an electronic baseline
#' fault for instance, without deciding for them.
#'
#' @param ex Expression matrix, after compensation.
#' @param cols Column indices judged: the marker channels. Scatter is not, as
#'   flowAI excludes it by default.
#' @return named integer, events at or below the limit per channel with any,
#'   with attribute `events`, the number of distinct events (one event can be
#'   below the limit in several channels, as flowAI's total_UNIQUE counts).
#' @keywords internal
lower_limit_outliers <- function(ex, cols) {
  by <- integer(0); hit <- rep(FALSE, nrow(ex))
  for (i in intersect(cols, seq_len(ncol(ex)))) {
    x <- ex[, i]
    neg <- x[is.finite(x) & x < 0]
    if (length(neg) < 2L) next
    lim <- stats::median(neg) - 3.5 * stats::mad(neg) / 0.6745
    h <- !is.na(x) & x <= lim
    if (any(h)) {
      by[colnames(ex)[i]] <- sum(h)
      hit <- hit | h
    }
  }
  structure(by, events = sum(hit))
}

#' Cap values at the top of each channel's range
#'
#' The behaviour of earlier versions, kept for `--keep-margin-events`: every
#' value above a channel's range is set to that range, the clamping flowCore's
#' `read.FCS()` does by default. Only channels whose range is known are capped,
#' so a floating-point channel whose `$PnR` describes some other scale (see
#' [linearise_channels()]) is left alone rather than cut in the middle of its
#' data.
#'
#' @param ex Expression matrix, linear units.
#' @param scale The `scale` table from [linearise_channels()].
#' @param used Column indices to cap. Default every column.
#' @param warn_frac Name a channel in a warning when more than this fraction of
#'   its events was capped. Default `0.01`.
#' @param label File name for the log line.
#' @return `ex` with the out-of-range values capped.
#' @keywords internal
clamp_to_declared_range <- function(ex, scale, used = seq_len(ncol(ex)),
                                    warn_frac = 0.01, label = "") {
  n_clamped <- 0L; many <- character(0)
  for (i in intersect(used, seq_len(ncol(ex)))) {
    r <- scale$range[i]
    if (!is.finite(r) || r <= 0) next
    over <- which(ex[, i] > r)
    if (!length(over)) next
    if (length(over) > warn_frac * nrow(ex))
      many <- c(many, sprintf("%s (%.1f%%)", colnames(ex)[i], 100 * length(over) / nrow(ex)))
    ex[over, i] <- r
    n_clamped <- n_clamped + length(over)
  }
  if (n_clamped > 0L)
    log_msg("  ", label, ": ", n_clamped, " value(s) above their channel's range ",
            "capped at it (--keep-margin-events)")
  if (length(many))
    log_msg("  WARNING ", label, ": more than ", 100 * warn_frac, "% of events were above ",
            "the range in ", paste(many, collapse = ", "), ". Capped, but check ",
            "that the declared range is right for these channels")
  ex
}

#' Derive a sample label from the FCS keywords or filename
#' WHY: wells rarely carry patient IDs; this gives a stable plot label when no
#' sample map is supplied. $WELLID is preferred, then $SMNO, then the filename.
#' @param fname The fname.
#' @param kw The kw.
#' @return the sample label, one string.
#' @keywords internal
derive_sample_id <- function(fname, kw = NULL) {
  for (k in c("$WELLID", "$SMNO", "WELL ID", "$SRC")) {
    v <- kw[[k]]
    if (!is.null(v) && nzchar(trimws(v))) return(trimws(v))
  }
  # fall back to a leading well-like token, else the filename stem
  m <- regmatches(fname, regexpr("^[A-H][0-9]{1,2}", fname))
  if (length(m) && nzchar(m)) return(m)
  sub("\\.fcs$", "", fname, ignore.case = TRUE)
}

#' Group files into panels by their exact marker set
#'
#' WHY: markers define the feature space. Two files with different marker sets
#' have no common space, so binding them and embedding gives meaningless
#' coordinates -- the original template's blind row-bind produced NA columns for
#' every non-shared channel and then aborted on its own finiteness check.
#'
#' @param reads Named list of objects returned by [read_fcs_resolved()].
#' @param labels Vector of labels, one per row of coords.
#' @param optional Marker names that do NOT take part in the fingerprint, so a
#'   reagent present in only some files does not split the cohort into two
#'   panels. Scored where present, UNAVAILABLE where absent. Default none.
#' @return list(assignment = named character (sample_id -> panel), panels = list)
#' @examples
#' set.seed(1)
#' x <- example_cohort()
#' fp <- fingerprint_panels(x$reads)
#' fp$assignment
#' fp$panels[[1]]$markers
#' @export
fingerprint_panels <- function(reads, labels = NULL, optional = character(0)) {
  # MARKERS THAT DO NOT DEFINE THE PANEL. A reagent stained in some files and
  # not others splits the cohort in two, and each half then gets its own
  # embedding, its own figures and its own file names. That is the right answer
  # when the two halves really are different panels. It is the wrong answer for
  # one added antibody: CD16 on this cohort is in 12 files of 20, and letting it
  # split the run buys three monocyte subsets at the cost of every UMAP position
  # becoming incomparable between the halves, plus a doubled figure set.
  #
  # Naming a marker here keeps it out of the fingerprint, so the files stay one
  # panel and one embedding, while the marker itself stays in `marker_cols` for
  # the files that carry it. A population needing it scores on those files and
  # is reported UNAVAILABLE on the rest, which is the same answer the split gave
  # without the cost.
  fp <- vapply(reads, function(r)
    paste(setdiff(sort(names(r$marker_cols)), optional), collapse = "|"), "")
  uf <- unique(fp)
  pname <- if (!is.null(labels) && length(labels) == length(uf)) labels else
    paste0("panel_", seq_along(uf))
  assignment <- setNames(pname[match(fp, uf)], vapply(reads, `[[`, "", "sample_id"))
  panels <- lapply(seq_along(uf), function(i) {
    idx <- which(fp == uf[i])
    # The panel's marker list is the INTERSECTION over its files, not the first
    # file's. With an optional marker the files in one panel no longer carry
    # identical sets, and taking the first file's would put a marker into the
    # embedding that 8 of 20 files cannot supply.
    .common <- Reduce(intersect, lapply(reads[idx], function(r) names(r$marker_cols)))
    list(name = pname[i], markers = sort(.common),
         samples = vapply(reads[idx], `[[`, "", "sample_id"), n_files = length(idx))
  })
  names(panels) <- pname
  if (length(panels) > 1L) {
    log_msg(length(panels), " distinct panels detected, each gets its own embedding")
    all_m <- unique(unlist(lapply(panels, `[[`, "markers")))
    for (p in panels) {
      miss <- setdiff(all_m, p$markers)
      log_msg("  ", p$name, ": ", p$n_files, " file(s), ", length(p$markers),
              " markers", if (length(miss)) paste0("; lacks: ", paste(miss, collapse = ", ")) else "")
    }
  }
  list(assignment = assignment, panels = panels)
}

# =============================================================================

#' The marker name cyRAVEN resolves from an FCS description
#'
#' Spectral instruments write `$PnS` as `"CD45 : SparkUV-387 - Area"`, the
#' antibody, the detector, and the pulse statistic in one string. The name a
#' population specification has to use is the antibody alone, so everything from
#' `" : "` onward is stripped. Where `$PnS` is empty the channel name `$PnN`
#' stands in.
#'
#' A raw file of a Sony ID7000 holds the laser and the detector there instead
#' (`"355nm : CH1 - Area"`, `"UV : CH1 - Area"`). That label names no marker, and
#' stripped it is the same for every detector of a laser, all but one of which
#' would then be dropped as duplicates. `$PnN` stands in for these too.
#'
#' EXTRACTED SO IT CANNOT DIVERGE. [read_fcs_resolved()] and
#' [report_input_check()] both need it, and for a while only the first had it:
#' `--check` then reported markers as the full `$PnS` string and told the user
#' that every population named a marker no file contained, on data where the run
#' itself would have resolved all of them. A false alarm from the one command
#' whose whole purpose is to catch real ones.
#'
#' @param desc `$PnS` values.
#' @param nm `$PnN` values, used where `desc` is empty.
#' @return Character vector of resolved marker names.
#' @keywords internal
marker_symbol <- function(desc, nm = NULL) {
  s <- trimws(sub(" : .*$", "", as.character(desc)))
  if (!is.null(nm)) {
    bad <- is.na(s) | !nzchar(s) | grepl(" : CH[0-9]+( - (Area|Height|Width))?$", desc)
    s[bad] <- as.character(nm)[bad]
  }
  s
}
