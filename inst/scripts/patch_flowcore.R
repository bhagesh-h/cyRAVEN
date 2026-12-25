#!/usr/bin/env Rscript
# Install flowCore with the fix for a $SPILLOVER keyword held as a matrix.
#
# flowCore's getSpilloverFromFlowFrame() tests
#   if (class(mySpill) != "matrix")
# Since R 4.0 a matrix has two classes, c("matrix", "array"), and since R 4.2 a
# condition of length two is an error. read.FCS() stores $SPILLOVER as a matrix,
# so the function fails on every compensated file. flowCore calls it for a
# Gating-ML gate declared compensation-ref="FCS", such as an --export-gates file
# applied with flowUtils. cyRAVEN does not call it.
#
# The upstream fix is one line, `if (!is(mySpill, "matrix"))` (RGLab flowCore
# commit 903b5b3, issue #272, 2024-08-22). The flowCore releases 2.18.0
# (Bioconductor 3.20, used in the image), 2.20.0 and 2.22.1 do not have it.
#
# This script downloads the flowCore source of the Bioconductor release in use,
# replaces the line, notes the change in the field `cyRAVENPatch` of its
# DESCRIPTION and installs it. The version number stays the same. A source that
# has the fix is left as it is. A source with neither line stops the build.
#
# Usage:
#   Rscript patch_flowcore.R            # into the default library
#   Rscript patch_flowcore.R path/lib   # into another library, for testing
args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args)) args[[1]] else .libPaths()[1]
bad <- 'if (class(mySpill) != "matrix")'
good <- 'if (!is(mySpill, "matrix"))'

tmp <- tempfile("flowCore_")
dir.create(tmp)
dl <- utils::download.packages(
    "flowCore",
    destdir = tmp,
    type = "source",
    repos = BiocManager::repositories()
)
if (!nrow(dl)) {
    stop("could not download the flowCore source", call. = FALSE)
}
utils::untar(dl[1, 2], exdir = tmp)
src <- file.path(tmp, "flowCore")
version <- read.dcf(file.path(src, "DESCRIPTION"), fields = "Version")[1, 1]

f <- file.path(src, "R", "eval-methods.R")
x <- readLines(f)
i <- grep(bad, x, fixed = TRUE)
if (!length(i)) {
    if (any(grepl(good, x, fixed = TRUE))) {
        message(
            "flowCore ",
            version,
            " already carries the fix; left as installed"
        )
        quit(save = "no")
    }
    stop(
        "flowCore ",
        version,
        ": neither the faulty nor the fixed line found in ",
        "R/eval-methods.R; review this patch against the new source",
        call. = FALSE
    )
}
x[i] <- sub(bad, good, x[i], fixed = TRUE)
writeLines(x, f)

d <- read.dcf(file.path(src, "DESCRIPTION"))
d <- cbind(
    d,
    cyRAVENPatch = paste(
        "getSpilloverFromFlowFrame(): !is(mySpill, \"matrix\") for",
        "class(mySpill) != \"matrix\" (upstream 903b5b3, issue #272)"
    )
)
write.dcf(d, file.path(src, "DESCRIPTION"))

message("installing flowCore ", version, " with the $SPILLOVER fix into ", lib)
utils::install.packages(src, lib = lib, repos = NULL, type = "source")

# Checked in a new R process, because a failed install only gives a warning.
chk <- sprintf(
    paste0(
        ".libPaths(c('%s', .libPaths())); f <- ",
        "deparse(get('getSpilloverFromFlowFrame', asNamespace('flowCore'))); ",
        "if (!any(grepl('is(mySpill, \"matrix\")', f, fixed = TRUE))) ",
        "quit(status = 1)"
    ),
    lib
)
if (system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(chk))) != 0L) {
    message("FAILED: the installed flowCore does not carry the fix")
    quit(status = 1L)
}
message("flowCore ", version, " installed with the $SPILLOVER fix")
