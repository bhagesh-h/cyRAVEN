# SECTION 2c -- INPUT VALIDATION WITHOUT ANALYSIS
# =============================================================================
#
# WHY THIS FILE EXISTS. Everything that makes an input wrong is knowable before
# a single event is read: whether the sheet covers every file, whether the
# specification names markers the panel contains, whether the declared group
# column exists and has more than one level, whether a subject's rows agree.
# None of that needs the data, yet all of it used to surface only partway
# through a run that costs many minutes on a real cohort. A misspelt marker name
# is the single most common cause of an empty frequency table, and the run
# reports it after the reading stage rather than before it.
#
# --check reads FCS HEADERS only, which is a keyword block per file rather than
# a matrix, and reports what the run would do. The point is that it is cheap
# enough to run every time the sheet is edited.

#' Report what a run would do, from headers and metadata alone
#'
#' @param fcs Paths to the FCS files.
#' @param smap Sample map or sheet-derived equivalent; may be NULL.
#' @param sheet Result of [read_samplesheet()], or NULL on the three-file route.
#' @param spec Population specification.
#' @param opt Parsed options.
#' @return invisible TRUE when nothing fatal was found, FALSE otherwise.
#' @keywords internal
report_input_check <- function(fcs, smap, sheet, spec, opt) {
  problems <- character(0)
  note <- function(...) problems <<- c(problems, paste0(...))

  log_msg(length(fcs), " FCS file(s) in ", opt$dir %||% "the file list")

  # ---- markers, from the keyword block of each file -------------------------
  per_file <- lapply(fcs, function(f) {
    kw <- tryCatch(flowCore::read.FCSheader(f)[[1]], error = function(e) NULL)
    if (is.null(kw)) { note("unreadable FCS header: ", basename(f)); return(NULL) }
    np <- suppressWarnings(as.integer(kw[["$PAR"]]))
    if (is.na(np)) return(character(0))
    # Resolve the name the SAME WAY the run will, via marker_symbol(): a
    # spectral $PnS reads "CD45 : SparkUV-387 - Area" and the run strips from
    # " : " onward. Reporting the raw string here made --check announce that
    # every population named a marker no file contained, on data where the run
    # resolved all of them -- a false alarm from the one command whose purpose
    # is to catch real ones.
    # kw_value(), not kw[[...]]: the guard that used to be here could not fire.
    # See kw_value() for why a missing $PnS aborted the command instead.
    s <- vapply(seq_len(np), function(i) kw_value(kw, i, "S"), character(1))
    n <- vapply(seq_len(np), function(i) kw_value(kw, i, "N"), character(1))
    if (is_mass_run(opt))
      return(names(resolve_mass_channels(n, s, keep = opt$viability_marker %||% character(0),
                                          ignore = .split_opt(opt[["ignore_channels", exact = TRUE]]))$markers))
    # A channel without a $PnS goes by its $PnN, in the spelling R gives it.
    s <- marker_symbol(s, make.names(n, unique = TRUE))
    s[nzchar(s)]
  })
  names(per_file) <- basename(fcs)
  markers <- sort(unique(unlist(per_file)))
  log_msg("markers resolved from $PnS across all files (", length(markers), "): ",
          paste(markers, collapse = ", "))
  shared <- Reduce(intersect, Filter(length, per_file))
  if (length(shared) && length(shared) < length(markers))
    log_msg("  present in EVERY file (", length(shared), "): ",
            paste(sort(shared), collapse = ", "))

  # ---- does the specification match the panel -------------------------------
  # `any_of` is a RESERVED KEY holding a nested disjunction, not a marker name.
  # score_populations() strips it before checking anything
  # (R/populations.R:157), and its members carry weaker semantics: a missing
  # DIRECT marker makes a population unavailable, whereas a disjunction survives
  # as long as one member remains. Reading `names(req)` flat counted the literal
  # key as a marker, so every specification carrying a disjunction -- the shipped
  # inst/config/config_cohorts.yaml among them -- was reported as naming a marker
  # no file contains, on a command that then ran to completion. Mirror the
  # scorer's rule here instead of approximating it.
  scatter   <- c("FSC-A", "FSC-H", "SSC-A", "SSC-H")
  # a pair: condition reads two markers through one derived channel
  direct_of <- function(req) expand_pair_markers(setdiff(names(req), "any_of"), spec)
  anyof_of  <- function(req) any_of_markers(req[["any_of"]])
  # each member's markers: one condition, or a named set that must all hold
  any_members <- function(req) {
    a <- req[["any_of"]]
    if (is.null(a)) list() else lapply(names(a), function(k)
      if (is.list(a[[k]])) names(a[[k]]) else k)
  }
  need_direct <- setdiff(unique(unlist(lapply(spec, direct_of))), scatter)
  need_any    <- setdiff(unique(unlist(lapply(spec, anyof_of))), scatter)
  need   <- unique(c(need_direct, need_any))

  # WHAT THE RUN ACTUALLY MATCHES, WHICH IS NOT WHAT THE HEADER SAYS.
  # read_fcs_resolved() makes each channel name syntactically valid the way R
  # does, so a name holding a hyphen, a slash or a space is changed: PE-A becomes
  # PE.A and "Blue B 710/50-A" becomes Blue.B.710.50.A. The scored matrix carries
  # the changed names, while this check and --list-channels both read the
  # original.
  #
  # Comparing the specification against the ORIGINAL therefore passed a config
  # the run could not score. Observed on a panel with no $PnS labels, where every
  # channel is a detector name: --check reported "every named marker is present",
  # and the run then reported every population UNAVAILABLE, raised no error, and
  # stopped several stages later for an unrelated-looking reason. A check that
  # gives a false all-clear is worse than no check, so it compares against both
  # spellings and distinguishes the two failures.
  scorable <- make.names(markers)
  # WHICH SPELLING THE RUN ACTUALLY MATCHES, established from the run path
  # rather than assumed: score_populations() compares the specification's names
  # against colnames(tmat), and pipeline.R sets those with
  # `colnames(tmat) <- avail`, where avail comes from names(rd$marker_cols) --
  # the resolved marker symbols, hyphens and all. make.names() is applied
  # nowhere on the run path; it appears only in this file.
  #
  # So a hyphenated name in the config is CORRECT, and this check previously had
  # the comparison the wrong way round: it flagged TCR-Vd1 and HLA-DR as
  # unmatchable and told the user to write TCR.Vd1 and HLA.DR, which is the
  # spelling that genuinely matches nothing. Following that advice would have
  # broken a working configuration and reported every affected population
  # UNAVAILABLE without raising an error -- the exact failure the message warns
  # about, caused by the message. Verified against a reference run whose config
  # uses TCR-Vd1 and which scores 10,783 Vd1 T cells.
  #
  # The real failure is the opposite one: a config written in R's syntactic
  # form, which the run cannot match against the raw symbol.
  mis_spelled <- need_direct[!need_direct %in% markers & need_direct %in% scorable]
  # In neither spelling: genuinely not in these files.
  absent <- setdiff(need_direct, union(markers, scorable))
  # A disjunction is only fatal when EVERY member is gone, so report those
  # populations rather than the individual names. Members are matched against
  # both spellings for the same reason as above.
  dead_any <- names(spec)[vapply(spec, function(req) {
    mem <- any_members(req)
    length(mem) > 0L && !any(vapply(mem, function(mk)
      all(mk %in% union(markers, scorable)), logical(1)))
  }, logical(1))]
  log_msg("population specification: ", length(spec), " population(s) needing ",
          length(need), " marker(s)")
  if (length(mis_spelled)) {
    orig <- setNames(markers, scorable)[mis_spelled]
    note(length(mis_spelled), " channel name(s) in the specification are written ",
         "in R's syntactic form, which the run does not use: ",
         paste(mis_spelled, collapse = ", "), ". Write them exactly as the files ",
         "spell them: ", paste(unname(orig), collapse = ", "),
         ". Marker symbols are matched verbatim against $PnS, so a hyphen, a ",
         "slash or a space is kept and must appear in the config too (quote the ",
         "value in YAML if it starts with a character YAML reserves); ",
         "--list-channels prints the exact string. Left as they are, every ",
         "population using them is reported UNAVAILABLE and no error is raised.")
  }
  if (length(absent)) {
    note("the specification names ", length(absent),
         " marker(s) no file contains: ", paste(absent, collapse = ", "),
         ". Those populations would be reported UNAVAILABLE. Names must match ",
         "$PnS exactly.")
  } else if (!length(mis_spelled)) {
    log_msg("  every named marker is present")
  }
  if (length(dead_any))
    note(length(dead_any), " population(s) whose any_of disjunction has no ",
         "member in the panel: ", paste(dead_any, collapse = ", "),
         ". Those would be reported UNAVAILABLE.")
  # `shared` is the intersection of the RAW header names, so it has to be put on
  # the same footing as the specification before the two are compared. Comparing
  # sanitised specification names against raw shared names made every marker in
  # a correctly written config look present-in-some-files-but-not-all.
  shared_ok <- unique(c(shared, make.names(shared)))
  # Partial loss inside a disjunction is survivable, so it is a note and not a
  # problem -- the same distinction score_populations() makes when it logs
  # "any_of reduced to ...".
  thin_any <- setdiff(intersect(need_any, union(markers, scorable)), shared_ok)
  if (length(thin_any))
    log_msg("  NOTE any_of member(s) present in some files but not all: ",
            paste(sort(thin_any), collapse = ", "),
            " (the disjunction narrows where they are absent)")
  partial <- setdiff(need_direct, shared_ok)
  partial <- setdiff(partial, absent)
  if (length(partial))
    log_msg("  NOTE present in some files but not all: ",
            paste(partial, collapse = ", "),
            " (those populations are scored only where the marker exists)")

  # ---- coverage and study design -------------------------------------------
  if (is.null(smap)) {
    log_msg("no sample sheet: identifiers will be derived from filenames, and ",
            "no between-group comparison is possible")
  } else {
    log_msg("sheet covers all ", length(fcs), " input file(s)")
    extra_rows <- setdiff(smap$file, basename(fcs))
    if (length(extra_rows))
      log_msg("  NOTE ", length(extra_rows), " sheet row(s) name files not in ",
              "this run (harmless): ", paste(utils::head(extra_rows, 5),
                                             collapse = ", "))
    if ("patient_id" %in% names(smap)) {
      np <- length(unique(smap$patient_id))
      log_msg("  ", np, " subject(s) across ", nrow(smap), " acquisition(s)")
      if (np == nrow(smap))
        log_msg("    one acquisition per subject, so sample-level and ",
                "donor-level tests coincide")
    }
    if (isTRUE(any(smap$is_control)))
      log_msg("  ", sum(smap$is_control), " file(s) declared as controls")
  }

  # WHERE THE STUDY COLUMNS LIVE DEPENDS ON THE ROUTE. On the one-sheet route
  # (--samples) read_samplesheet() has already merged everything, so
  # sheet$patients is populated by the time this runs. On the three-file route
  # (--sample-map + --patient-table) `sheet` is NULL and the patient table is
  # not read until STEP 5 -- long after --check returns -- so a group column
  # living there looked absent and EVERY such run was told
  # "--group-column 'cohort' is not a column of the sheet" on a command that
  # then ran to completion and produced the comparison. Read it here.
  #
  # Defensively, and with the default maps: this is a validation stage, so a
  # patient table that cannot be parsed must not stop the check from reporting
  # everything else it found.
  patients <- sheet$patients
  if (is.null(patients) && !is.null(opt$patient_table))
    patients <- tryCatch(load_patient_table(opt$patient_table),
                         error = function(e) NULL)

  gcol <- opt$group_column
  if (!is.null(gcol)) {
    src <- if (!is.null(patients) && gcol %in% names(patients))
      patients else smap
    if (is.null(src) || !gcol %in% names(src)) {
      note("--group-column '", gcol, "' is not a column of the sheet. ",
           "Available: ", paste(setdiff(names(src %||% smap), "file"),
                                collapse = ", "))
    } else {
      lv <- table(trimws(as.character(src[[gcol]])))
      lv <- lv[names(lv) != "" & !is.na(names(lv))]
      log_msg("--group-column ", gcol, ": ",
              paste(names(lv), lv, sep = " n=", collapse = "; "))
      if (length(lv) < 2L)
        note("--group-column '", gcol, "' has fewer than two levels, so no ",
             "between-group comparison can be made.")
      if (!is.null(opt$reference_group) && !opt$reference_group %in% names(lv))
        note("--reference-group '", opt$reference_group, "' is not one of the ",
             "levels of ", gcol, ": ", paste(names(lv), collapse = ", "))
      if (any(lv < 3L))
        log_msg("  NOTE group(s) with fewer than 3 samples: ",
                paste(names(lv)[lv < 3L], collapse = ", "),
                " - a rank test on them has little power whatever the effect")
    }
  }

  bcol <- opt[["batch_column", exact = TRUE]]
  if (!is.null(bcol)) {
    src <- if (!is.null(smap) && bcol %in% names(smap)) smap else patients
    if (is.null(src) || !bcol %in% names(src))
      note("--batch-column '", bcol, "' is not a column of the sheet.")
    else
      log_msg("--batch-column ", bcol, ": ",
              length(unique(src[[bcol]])), " batch(es)")
  }

  if (!is.null(sheet$counts))
    log_msg("absolute counts: ", length(unique(sheet$counts$population)),
            " population(s) for ", length(unique(sheet$counts$sample_id)),
            " sample(s)")
  if (length(sheet$study_columns))
    log_msg("study variable(s) usable as --group-column or --batch-column: ",
            paste(sheet$study_columns, collapse = ", "))

  # ---- verdict --------------------------------------------------------------
  if (length(problems)) {
    log_msg("")
    log_msg(length(problems), " PROBLEM(S) that would affect the run:")
    for (p in problems) log_msg("  - ", p)
    log_msg("")
    log_msg("--check made no changes and analysed nothing.")
    return(invisible(FALSE))
  }
  log_msg("")
  log_msg("no problems found. Remove --check to run the analysis.")
  invisible(TRUE)
}

#' One `$Pn*` keyword, or "" when the file does not carry it
#'
#' read.FCSHeader returns a NAMED CHARACTER VECTOR rather than a list, and `[[`
#' on one raises "subscript out of bounds" for a name that is absent, where the
#' same call on a list returns NULL. An `if (is.null(v))` guard therefore never
#' runs: the error is raised before it is reached.
#'
#' A parameter with no `$PnS` is ordinary rather than exceptional. Time channels
#' routinely carry none, and some instruments omit it for scatter. Reading a
#' cohort containing one used to abort the whole command.
#'
#' @param kw Keyword vector from [flowCore::read.FCSheader()].
#' @param i Parameter index.
#' @param suffix "N" or "S".
#' @return Trimmed character scalar, "" when absent or NA.
#' @keywords internal
kw_value <- function(kw, i, suffix) {
  key <- paste0("$P", i, suffix)
  if (!key %in% names(kw)) return("")
  v <- kw[[key]]
  if (is.null(v) || is.na(v)) "" else trimws(as.character(v))
}

# --list-channels ------------------------------------------------------------
#
# WHY THIS IS A FLAG AND NOT A SNIPPET. Writing a specification requires knowing
# the name to put in it, and on a spectral panel that name is not what the
# instrument recorded: $PnS reads "CD45 : SparkUV-387 - Area" and the run uses
# "CD45". Getting it wrong produces a full set of tables containing zeros, which
# is the most common way a run fails.
#
# That left every user dumping the keyword block with an ad-hoc Rscript one-liner
# against the FIRST file. Two things are wrong with that. It shows the raw
# keyword rather than the name the run resolves, so it does not answer the
# question being asked; and reading one file cannot detect the panel differing
# between files, which is the failure worth catching before a run rather than
# during one.

#' Is a channel an extracted autofluorescence or unmixing channel
#'
#' Spectral unmixing writes extracted autofluorescence back as extra channels,
#' named `[AF color 2]` on the Sony ID7000 or `AF` elsewhere. Alexa Fluor
#' stains share the prefix: `AF488-A` and `AF700-A` are Alexa Fluor 488 and 700,
#' real stains. So `AF` counts only as a whole word (followed by a space,
#' `.`, `_`, `-` or the end), never when a wavelength of three digits follows it,
#' as in `AF 700-A`. A looser `^AF` would drop real markers without an error.
#' Names are also recognised as `alter.names` writes them: `AF.A`, and
#' `X.AF.color.2..A` for `[AF color 2]-A`.
#'
#' @param x Character vector of channel or marker names.
#' @return Logical vector the length of `x`.
#' @keywords internal
is_autofluorescence_channel <- function(x) {
  grepl("^(\\[|X\\.)?AF(?![ ._-]*[0-9]{3})([ ._-]|\\]|$)|autofluor|unmix", x,
        ignore.case = TRUE, perl = TRUE)
}

#' List the acquisition parameters and the names the run resolves them to
#'
#' One row per parameter: index, the detector name (`$PnN`), the description
#' (`$PnS`), the symbol the run resolves it to, and how the run will use it. The
#' resolved symbol is the string a population specification has to name.
#'
#' Reads headers only, so it costs nothing on large files, and reads every file
#' rather than the first so a panel that differs between files is reported.
#'
#' With `ignore` and `optional`, the files are compared as the run will compare
#' them: channels matched by `--ignore-channels` are dropped before the panel
#' fingerprint, and markers named by `--panel-optional-markers` do not enter it.
#' The split without them is reported beside, so a suggested fix can be
#' confirmed before a run.
#'
#' @param fcs Paths to the FCS files.
#' @param ignore Patterns as given to `--ignore-channels` (see
#'   [ignore_channel_match()]), or NULL.
#' @param optional Marker names as given to `--panel-optional-markers`, or NULL.
#' @param platform `"fluorescence"` or `"mass"`.
#' @param keep Channels to keep without a target, see [resolve_mass_channels()].
#' @return invisible data.frame of the reference file's parameters.
#' @keywords internal
list_channels <- function(fcs, ignore = NULL, optional = NULL, platform = "fluorescence",
                          keep = character(0)) {
  mass <- identical(platform, "mass")
  optional <- optional[nzchar(optional %||% character(0))]
  read_params <- function(f) {
    kw <- tryCatch(flowCore::read.FCSheader(f)[[1]], error = function(e) NULL)
    if (is.null(kw)) return(NULL)
    np <- suppressWarnings(as.integer(kw[["$PAR"]]))
    if (is.na(np)) return(NULL)
    get_kw <- function(suffix) vapply(seq_len(np), function(i) kw_value(kw, i, suffix),
                                      character(1))
    n <- get_kw("N")
    s <- get_kw("S")
    f <- get_kw("FEATURE")
    sym <- marker_symbol(s, make.names(n, unique = TRUE))
    if (mass) {
      mk <- resolve_mass_channels(n, s, keep, ignore)$markers
      sym[unname(mk)] <- names(mk)
    }
    data.frame(idx = seq_len(np), name = n, desc = s, feature = f, symbol = sym,
               stringsAsFactors = FALSE, check.names = FALSE)
  }

  # The role column is what read_fcs_resolved() decides, by calling the same
  # function: one channel per detector, area where the detector records it,
  # height where it records only height, and scatter matched by its own patterns
  # because it is used for gating rather than as a marker.
  role_of <- function(nm, ds, feat = NULL) {
    if (mass) {
      rc <- resolve_mass_channels(nm, ds, keep, ignore)
      out <- rep("ignored, no target named", length(nm))
      out[resolve_mass_channels(nm, ds, keep)$markers] <- "ignored, --ignore-channels"
      out[mass_isotope(nm) %in% c("Ir191", "Ir193")] <- "ignored, DNA, the other isotope is used"
      out[rc$markers] <- "marker"
      t <- rc$technical
      out[unname(t)] <- c(dna = "DNA, finds cells and doublets", bead = "bead metal, finds beads",
                          time = "ignored, acquisition time")[names(t)]
      out[unname(t)][is.na(out[unname(t)])] <- "finds doublets"
      return(out)
    }
    rc <- resolve_channels(nm, ds, features = feat)
    pf <- pulse_feature(nm, ds, feat)
    scatter <- c("FSC.*A(rea)?$", "FSC.*H(eight)?$", "SSC.*A(rea)?$", "SSC.*H(eight)?$")
    is_sc <- Reduce(`|`, lapply(scatter, function(p) grepl(p, nm) | grepl(p, ds)))
    is_time <- grepl("^Time", nm, ignore.case = TRUE) |
               grepl("^Time", ds, ignore.case = TRUE)
    out <- rep("ignored, no pulse area or height", length(nm))
    out[pf %in% "W"] <- "ignored, pulse width"
    out[pf %in% "H"] <- "ignored, the detector's area channel is used"
    out[pf %in% "A"] <- "ignored, a duplicate name"
    out[rc$markers] <- ifelse(pf[rc$markers] %in% "H", "marker, pulse height", "marker")
    out[intersect(unlist(rc$markers), which(is_autofluorescence_channel(nm) |
      is_autofluorescence_channel(marker_symbol(ds, nm))))] <- "ignored, autofluorescence, not a stain"
    out[is_sc]   <- "scatter, used for gating"
    out[is_time] <- "ignored, acquisition time"
    out
  }

  ref <- NULL
  for (f in fcs) { ref <- read_params(f); if (!is.null(ref)) { ref_file <- f; break } }
  if (is.null(ref)) {
    log_msg("no readable FCS header in ", length(fcs), " file(s)")
    return(invisible(NULL))
  }
  ref$role <- role_of(ref$name, ref$desc, ref$feature)
  if (length(ignore)) {
    .ig <- startsWith(ref$role, "marker") & ignore_channel_match(ref$symbol, ignore)
    ref$role[.ig] <- "ignored, --ignore-channels"
  }
  if (length(optional)) {
    .op <- startsWith(ref$role, "marker") & ref$symbol %in% optional
    ref$role[.op] <- paste0(ref$role[.op], ", optional (not in the panel fingerprint)")
  }

  log_msg(length(fcs), " file(s); parameters listed from ", basename(ref_file))
  log_msg("")
  cat(sprintf("%-5s %-22s %-38s %-16s %s\n",
              "idx", "$PnN", "$PnS", "resolves to", "role"))
  cat(strrep("-", 110), "\n", sep = "")
  for (i in seq_len(nrow(ref)))
    cat(sprintf("P%-4d %-22s %-38s %-16s %s\n", ref$idx[i],
                substr(ref$name[i], 1, 22), substr(ref$desc[i], 1, 38),
                substr(ref$symbol[i], 1, 16), ref$role[i]))
  cat("\n")

  usable <- sort(ref$symbol[startsWith(ref$role, "marker")])
  log_msg(length(usable), " marker name(s) to use in a specification:")
  log_msg("  ", paste(usable, collapse = ", "))
  # THE NAME TO WRITE IS NOT ALWAYS THE NAME ABOVE. Channel names are made
  # syntactically valid when the files are read, so anything but a letter, a
  # digit or a dot becomes a dot. A specification written from the line above
  # then matches nothing, reports every population UNAVAILABLE and raises no
  # error. Panels labelled CD3, CD4, CD14 are unaffected, which is why this was
  # not obvious; a panel with no $PnS labels, where every name is a detector, is
  # affected throughout.
  # Names carrying a hyphen, slash or space are matched VERBATIM by the run
  # (see the note beside mis_spelled above), so the only thing to say about
  # them is that they must be copied exactly and may need quoting in YAML.
  # This previously told the user to rewrite them in R's syntactic form, which
  # is the one spelling that matches nothing.
  .needs_quote <- usable[make.names(usable) != usable]
  if (length(.needs_quote)) {
    log_msg("  NOTE ", length(.needs_quote), " of those name(s) contain a hyphen, ",
            "slash or space. Copy them into the config exactly as printed above ",
            "-- they are matched verbatim -- and quote the value in YAML where ",
            "it would otherwise be ambiguous:")
    for (k in .needs_quote) log_msg("    \"", k, "\"")
  }

  # ---- does every file carry the same panel ---------------------------------
  if (length(fcs) > 1L) {
    raw <- lapply(fcs, function(f) {
      p <- read_params(f)
      if (is.null(p)) return(NULL)
      sort(p$symbol[startsWith(role_of(p$name, p$desc, p$feature), "marker")])
    })
    names(raw) <- basename(fcs)
    bad <- names(raw)[vapply(raw, is.null, logical(1))]
    raw <- Filter(Negate(is.null), raw)
    # What the run fingerprints: ignored channels dropped at reading, optional
    # markers left out of the fingerprint (fingerprint_panels()).
    .fp <- function(x) setdiff(x[!ignore_channel_match(x, ignore)], optional)
    others <- lapply(raw, .fp)
    usable_fp <- .fp(usable)
    same <- vapply(others, function(x) identical(x, usable_fp), logical(1))
    log_msg("")
    if (length(ignore) || length(optional)) {
      .n_raw <- length(unique(vapply(raw, paste, "", collapse = "|")))
      .n_fp <- length(unique(vapply(others, paste, "", collapse = "|")))
      log_msg("panels: ", .n_raw, " from the files as they are; ", .n_fp, " with ",
              paste(c(if (length(ignore)) "--ignore-channels",
                      if (length(optional)) "--panel-optional-markers"),
                    collapse = " and "), " applied")
    }
    if (all(same)) {
      log_msg("every file carries the same ", length(usable_fp), " marker(s)",
              if (length(ignore) || length(optional)) " once the options are applied: one panel" else "")
    } else {
      log_msg("PANEL DIFFERS between files. ", sum(!same), " of ", length(others),
              " do not match ", basename(ref_file), ":")
      for (nm in names(others)[!same]) {
        miss <- setdiff(usable_fp, others[[nm]])
        extra <- setdiff(others[[nm]], usable_fp)
        log_msg("  ", nm,
                if (length(miss)) paste0("  missing: ", paste(miss, collapse = ", ")) else "",
                if (length(extra)) paste0("  extra: ", paste(extra, collapse = ", ")) else "")
      }
      log_msg("A population naming a marker some files lack is UNAVAILABLE in ",
              "those files, not an error.")
      # NAME THE FIX, NOT JUST THE SYMPTOM.
      #
      # A differing panel is not itself the problem. The problem is what it
      # causes: the fingerprint is the set of resolved marker names, so files
      # that differ become separate panels, each with its own cofactor,
      # thresholds and embedding, and a cohort quietly stops being one cohort.
      # Twelve comparable files have become seven panels this way.
      #
      # A marker stained in only a minority of files is mechanical enough to
      # detect without judgement, so it is named here with the exact flag that
      # merges the cohort. It is legitimate, so the choice has to be made
      # deliberately. Anything else is reported as a genuine panel difference
      # and left alone, because that is a decision about the experiment rather
      # than about the file format. Autofluorescence channels, whose number
      # varies per acquisition, are set aside at reading and never get here.
      .all <- unique(unlist(others))
      .n_with <- vapply(.all, function(s)
        sum(vapply(others, function(x) s %in% x, logical(1))), integer(1))
      .varies <- names(.n_with)[.n_with < length(others)]
      .minority <- .varies[.n_with[.varies] < length(others) / 2]
      if (length(.minority)) {
        log_msg("")
        log_msg("SUGGESTED FIX. These channels are why the files split:")
        for (s in .minority)
          log_msg("  '", s, "' is present in only ", .n_with[[s]], " of ",
                  length(others), " file(s)")
        log_msg("  Dropping them merges the cohort into one panel:")
        log_msg("    --ignore-channels '", paste(.minority, collapse = ","), "'")
        log_msg("  Quote it, or the shell expands [ and * itself. Dropped ",
                "before the fingerprint is computed, which is the only place ",
                "it works.")
        if (length(.minority))
          log_msg("  Keep a minority marker only if you accept that the answer ",
                  "covers those files alone, which is not a cohort-wide result.")
      }
    }
    if (length(bad))
      log_msg("unreadable header(s): ", paste(bad, collapse = ", "))
  }

  log_msg("")
  log_msg("--list-channels read headers only and analysed nothing.")
  invisible(ref)
}
