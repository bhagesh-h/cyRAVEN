# =============================================================================
# Package state, options, and messaging
# =============================================================================
#
# WHY THIS FILE EXISTS AT ALL. As a script, this codebase kept two mutable
# globals -- `COLORS` (rewritten by a --config colors: block) and
# `REFERENCE_GROUP` (the cohort every comparison is drawn against) -- and every
# figure function picked them up through a default argument evaluated at call
# time. That is a perfectly reasonable pattern in a script and an illegal one in
# a package: a namespace is locked after loading, so `COLORS <- ...` raises
# "cannot change value of locked binding", and assigning into the global
# environment instead is exactly what a package must never do.
#
# The remedy is the standard one: a private environment owned by the package,
# reached through accessors. Call sites keep the same shape -- a default of
# `colors = fcs_colors()` reads no worse than `colors = COLORS`, and is still
# evaluated at call time, so a re-theme still reaches every figure with no
# argument threading. What changes is that the state is now owned, inspectable,
# settable and restorable rather than ambient.

.cyRAVEN <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  .cyRAVEN$colors <- default_colors()
  .cyRAVEN$reference_group <- NULL
  op <- options()
  defaults <- list(
    cyRAVEN.verbose = "inform",
    cyRAVEN.max_raster_px = 30000L
  )
  toset <- !(names(defaults) %in% names(op))
  if (any(toset)) options(defaults[toset])
  invisible()
}

#' The colour palette every figure draws with
#'
#' @description
#' `fcs_colors()` returns the active palette; `set_fcs_colors()` replaces it,
#' merging over the built-in defaults so a partial specification does not blank
#' out the keys it omits.
#'
#' @details
#' Held in a private package environment rather than a global variable, so that
#' re-theming a run cannot leak into another session and the state can be
#' restored (`set_fcs_colors(NULL)`).
#'
#'   `NULL` to restore the defaults.
#' @return `fcs_colors()` returns the active named list of colours.
#'   `set_fcs_colors()` returns the previous value invisibly, so it can be
#'   restored with [on.exit()].
#' @seealso [default_colors()] for the full set of keys and what each controls.
#' @examples
#' old <- set_fcs_colors(list(gate_highlight = "#0072F0"))
#' fcs_colors()$gate_highlight
#' set_fcs_colors(old)
#' @export
fcs_colors <- function() {
  .cyRAVEN$colors %||% default_colors()
}

#' @param colors Named list of colours; defaults to the package palette. See [fcs_colors()].
#' @rdname fcs_colors
#' @export
set_fcs_colors <- function(colors) {
  old <- .cyRAVEN$colors
  .cyRAVEN$colors <- if (is.null(colors)) default_colors()
                     else utils::modifyList(default_colors(), colors)
  invisible(old)
}

#' Reference group of all comparisons
#'
#' @description
#' The reference group is figure-wide state: it decides which cohort is plotted
#' first, which one is drawn unfilled, which one keeps the reference colour, and
#' which one every statistical comparison is made against. Setting it once is
#' what keeps those four answers consistent across a result set.
#'
#' @return `reference_group()` returns the active label or `NULL`.
#'   `set_reference_group()` returns the previous value invisibly.
#' @examples
#' old <- set_reference_group("Healthy controls")
#' reference_group()
#' set_reference_group(old)
#' @export
reference_group <- function() {
  .cyRAVEN$reference_group
}

#' @param group The group.
#' @rdname reference_group
#' @export
set_reference_group <- function(group) {
  old <- .cyRAVEN$reference_group
  .cyRAVEN$reference_group <- group
  invisible(old)
}

# --- messaging ---------------------------------------------------------------
#
# WHY message() AND NOT cat(). A package must not write to stdout: cat() cannot
# be suppressed by suppressMessages(), cannot be captured by the calling code,
# and pollutes the output of anything that runs the pipeline programmatically.
# message() goes to stderr, is suppressible, and is what R CMD check expects.
#
# WHY A LEVEL AND NOT A verbose = TRUE ARGUMENT. Threading a flag through forty
# functions makes every signature longer and still cannot be set once for a whole
# run. An option can, and rOpenSci's guidance is explicit that verbosity belongs
# at package level rather than in each call.

fcs_verbosity <- function() {
  v <- getOption("cyRAVEN.verbose", "inform")
  if (!is.character(v) || length(v) != 1L || !v %in% c("none", "inform", "debug"))
    "inform" else v
}

# The run log is also kept in memory so that a run which FAILS can show what it
# had done up to the point it stopped. stderr is not enough for that: the
# container writes it to the terminal, and the person reading the results
# directory afterwards may never have seen it. The buffer is bounded because a
# cohort of several hundred files logs tens of thousands of lines and none of
# the early ones help diagnose a late failure.
.cyraven_log <- new.env(parent = emptyenv())
.cyraven_log$lines <- character(0)
.cyraven_log$stage <- NA_character_
.LOG_MAX <- 4000L

#' @noRd
log_record <- function(txt, stage = NULL) {
  if (!is.null(stage)) .cyraven_log$stage <- stage
  n <- length(.cyraven_log$lines)
  if (n >= .LOG_MAX)
    .cyraven_log$lines <- .cyraven_log$lines[seq.int(n - .LOG_MAX %/% 2L + 1L, n)]
  .cyraven_log$lines <- c(.cyraven_log$lines, txt)
  invisible(NULL)
}

#' @noRd
log_reset <- function() {
  .cyraven_log$lines <- character(0)
  .cyraven_log$stage <- NA_character_
  invisible(NULL)
}

#' @noRd
log_msg <- function(...) {
  txt <- paste0(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)
  log_record(txt)
  if (fcs_verbosity() == "none") return(invisible(NULL))
  message(txt)
}

#' @noRd
log_step <- function(...) {
  txt <- paste0(...)
  log_record(paste0("== ", txt), stage = txt)
  if (fcs_verbosity() == "none") return(invisible(NULL))
  bar <- strrep("=", 78)
  message("\n", bar, "\n", txt, "\n", bar)
}

#' @noRd
log_debug <- function(...) {
  if (fcs_verbosity() != "debug") return(invisible(NULL))
  message("[debug] ", ...)
}

#' How many forked workers fit in memory
#'
#' A forked R worker shares its parent's pages only until its garbage
#' collector runs: R keeps the mark bit in each object's header, so a
#' collection writes to every page that holds an object, and the worker gets
#' its own copy of the parent's heap. Each worker therefore costs about the
#' parent's resident size, whatever its own share of the work. On an open
#' spectral data set of 17 files the gate-uncertainty step forked 16 workers
#' of about 7 GB, and the residual-spillover screen two of 19 GB; a 40 GB
#' container limit killed the run, and nothing after the step was written.
#' This caps the workers at what the free memory holds: the container's
#' limit less its use (cgroup v2 or v1), else `MemAvailable`, divided by the
#' parent's resident size, with 20% kept free.
#' @param cores workers asked for.
#' @param label step name for the log line, or NULL for no log.
#' @return integer, at least 1 and at most `cores`.
#' @keywords internal
memory_safe_cores <- function(cores, label = NULL) {
  cores <- max(1L, as.integer(cores %||% 1L))
  if (cores < 2L || .Platform$OS.type != "unix") return(cores)
  rd1 <- function(f) tryCatch(trimws(readLines(f, n = 1L, warn = FALSE)),
                              error = function(e) NA_character_)
  num <- function(x) suppressWarnings(as.numeric(x))
  kb <- function(key) {
    l <- tryCatch(readLines("/proc/meminfo", warn = FALSE), error = function(e) character(0))
    v <- num(sub("^[^:]+:\\s*([0-9]+).*$", "\\1", l[startsWith(l, paste0(key, ":"))]))
    if (length(v)) v[1] * 1024 else NA_real_
  }
  free <- NA_real_
  lim <- num(rd1("/sys/fs/cgroup/memory.max"))
  if (is.finite(lim)) free <- lim - num(rd1("/sys/fs/cgroup/memory.current"))
  if (!is.finite(free)) {
    lim1 <- num(rd1("/sys/fs/cgroup/memory/memory.limit_in_bytes"))
    if (is.finite(lim1) && lim1 < 2^60)
      free <- lim1 - num(rd1("/sys/fs/cgroup/memory/memory.usage_in_bytes"))
  }
  avail <- kb("MemAvailable")
  if (!is.finite(free) || (is.finite(avail) && avail < free)) free <- avail
  st <- tryCatch(readLines("/proc/self/status", warn = FALSE), error = function(e) character(0))
  rss <- num(sub("^VmRSS:\\s*([0-9]+).*$", "\\1", st[startsWith(st, "VmRSS:")])) * 1024
  if (!length(rss) || !is.finite(rss[1]) || rss[1] <= 0 || !is.finite(free)) return(cores)
  n <- max(1L, min(cores, as.integer(floor(0.8 * free / rss[1]))))
  if (n < cores && !is.null(label))
    log_msg("  ", label, ": ", n, " worker(s) instead of ", cores, ", as each forked worker ",
            "can grow to the parent's ", round(rss[1] / 2^30, 1), " GB and ",
            round(free / 2^30, 1), " GB are free")
  n
}
