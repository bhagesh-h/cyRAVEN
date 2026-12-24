#!/usr/bin/env Rscript
# Command line of cyRAVEN. It reads the options and calls run_cyraven().
#
#   Rscript cyraven.R --dir data/ --outdir results/ ...
#
# is equivalent to
#
#   library(cyRAVEN)
#   run_cyraven(list(dir = "data/", outdir = "results/", ...))
#
# Its path after installation:
#   system.file("scripts", "cyraven.R", package = "cyRAVEN")

suppressPackageStartupMessages({
  if (!requireNamespace("optparse", quietly = TRUE))
    stop("the command-line front end needs the 'optparse' package:\n",
         "  install.packages(\"optparse\")", call. = FALSE)
  library(cyRAVEN)
  library(optparse)
})

# The text logo above the help, with the version of the installed package.
.args <- commandArgs(trailingOnly = TRUE)
if (any(.args %in% c("-h", "--help"))) writeLines(c(cyRAVEN:::cyraven_banner(), ""))

opt <- parse_args(
  OptionParser(option_list = cyRAVEN:::build_option_list(),
               description = paste(
                 "Finds the cell populations defined in the config in flow,",
                 "spectral and mass cytometry files, with gates placed in each",
                 "sample. Writes frequencies, marker expression, a UMAP, group",
                 "comparisons and an HTML report.")),
  args = .args)

# A failed run ends with a non-zero exit status, for shell scripts and CI.
ok <- withCallingHandlers(
  tryCatch({ run_cyraven(opt); TRUE },
           error = function(e) {
             message("\nERROR: ", conditionMessage(e))
             FALSE
           }),
  warning = function(w) {
    message("WARNING: ", conditionMessage(w))
    invokeRestart("muffleWarning")
  })

quit(status = if (isTRUE(ok)) 0L else 1L)
