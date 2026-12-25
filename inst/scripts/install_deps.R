#!/usr/bin/env Rscript
# Install the packages that DESCRIPTION declares.
#
# The list is read from DESCRIPTION, so there is no second list to keep up to
# date. BiocManager is used because flowCore and FlowSOM come from Bioconductor;
# it follows the BIOC_VERSION that the image sets.
#
# Usage:
#   Rscript install_deps.R              # DESCRIPTION in the working directory
#   Rscript install_deps.R path/to/DESCRIPTION

args <- commandArgs(trailingOnly = TRUE)
desc_path <- if (length(args)) args[[1]] else "DESCRIPTION"
if (
    !file.exists(desc_path) && file.exists(file.path(desc_path, "DESCRIPTION"))
) {
    desc_path <- file.path(desc_path, "DESCRIPTION")
}
if (!file.exists(desc_path)) {
    stop("DESCRIPTION not found at: ", desc_path, call. = FALSE)
}

dcf <- read.dcf(desc_path)

# Suggested packages are installed too: optparse for the command line, knitr for
# the vignettes and testthat for the tests.
fields <- c("Depends", "Imports", "Suggests")
raw <- unlist(lapply(intersect(fields, colnames(dcf)), function(f) dcf[1, f]))

pkgs <- unlist(strsplit(paste(raw, collapse = ","), ","))
pkgs <- trimws(sub("\\(.*", "", pkgs)) # drop version constraints
pkgs <- pkgs[nzchar(pkgs)]
pkgs <- setdiff(pkgs, c("R", rownames(installed.packages(priority = "base"))))
pkgs <- unique(pkgs)
# PeacoQC is used only by --peacoqc and brings some 33 packages (about 170 MB).
# CYRAVEN_SKIP_PEACOQC=1 leaves it out. FlowSOM is always installed, because the
# clustering uses the built-in SOM without it and the cluster tables change.
if (identical(Sys.getenv("CYRAVEN_SKIP_PEACOQC"), "1")) {
    pkgs <- setdiff(pkgs, "PeacoQC")
    message(
        "CYRAVEN_SKIP_PEACOQC=1: PeacoQC not installed (--peacoqc will be ",
        "unavailable)"
    )
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

message("installing ", length(pkgs), " package(s) declared in ", desc_path, ":")
message("  ", paste(sort(pkgs), collapse = ", "))

BiocManager::install(pkgs, ask = FALSE, update = FALSE)

# BiocManager::install() only warns when a package could not be installed, so
# each one is loaded here, and a missing one stops the build.
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
    message("\nFAILED to install: ", paste(missing, collapse = ", "))
    quit(status = 1L)
}
message("\nall declared dependencies present")
