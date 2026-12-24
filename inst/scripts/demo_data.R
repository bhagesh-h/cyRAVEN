#!/usr/bin/env Rscript
# Write the demonstration data of the README: 35 FCS files, a sample sheet and a
# population specification.
#
# Source: the GvHD data set distributed with flowCore (Brinkman et al. 2007,
# Biol Blood Marrow Transplant 13:691; Artistic-2.0, as flowCore). Peripheral
# blood of recipients of allogeneic blood and marrow transplants, drawn at
# successive visits and stained with a four-colour myeloid panel. Nothing is
# downloaded.
#
# The data have:
#   five patients with seven visits each; a visit is an acquisition batch
#   two GvHD grades. Only one patient has grade 1, so with one value per donor
#     no difference is tested
#   CD45 for the parent gate and a Time channel for the acquisition check
#   2,205 to 66,105 events per file
#
# There are no healthy controls. Both groups are transplant recipients, so a
# difference between them is one of GvHD grade, not of disease against health.
#
# Changes to the files:
#
# 1. $PnS holds the marker and its fluorochrome ("CD15 FITC"). Only the marker
#    is kept, because a specification names markers.
#
# 2. FL2-A is removed. It is the pulse area of the detector whose height is
#    FL2-H (CD45). cyRAVEN prefers area to height, so CD45 would be read from
#    area and the other three markers from height, and the two are not on the
#    same scale.
#
# 3. flowCore holds the values on a linear scale, but the keywords still say
#    logarithmic: `$PnE 4,0` and `$PnR 1024`, with values up to 10,000. FCS 3.1
#    allows a logarithmic scale only for integers, and a reader that follows
#    these keywords takes 1024 as the highest value. Each such channel is
#    declared linear (`$PnE 0,0`) with a range of 10^4.
#
# The event values are not changed.
#
# Usage:
#   Rscript demo_data.R <output_directory>

suppressPackageStartupMessages(library(flowCore))

args <- commandArgs(trailingOnly = TRUE)
OUT <- if (length(args)) args[1] else "demo"
FCS <- file.path(OUT, "fcs")

say <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

dir.create(FCS, recursive = TRUE, showWarnings = FALSE)

utils::data("GvHD", package = "flowCore", envir = environment())
gv <- get("GvHD", envir = environment())
pd <- pData(gv)

#' Reduce each `$PnS` to the marker symbol and drop the redundant area channel.
#' See the header for why each step is required.
prepare_frame <- function(ff, sid) {
    # setdiff() also works when the frame does not have the channel
    ff <- ff[, setdiff(colnames(ff), "FL2-A")]
    pdat <- pData(parameters(ff))
    d <- as.character(pdat$desc)
    has <- !is.na(d) & nzchar(trimws(d))
    d[has] <- sub("\\s.*$", "", trimws(d[has]))
    pdat$desc <- d
    pData(parameters(ff)) <- pdat
    # numbered as in the frame without FL2-A, like its parameters
    for (i in which(has)) {
        keyword(ff)[[paste0("$P", i, "S")]] <- d[i]
    }
    # declare the channels linear, see point 3 at the top
    for (i in seq_len(nrow(pdat))) {
        e <- keyword(ff)[[paste0("$P", i, "E")]]
        pne <- as.numeric(strsplit(
            if (is.null(e)) "0,0" else as.character(e),
            ","
        )[[1]])
        if (length(pne) && is.finite(pne[1]) && pne[1] > 0) {
            top <- 10^pne[1] *
                (if (length(pne) > 1L && pne[2] > 0) pne[2] else 1)
            keyword(ff)[[paste0("$P", i, "E")]] <- "0,0"
            keyword(ff)[[paste0("$P", i, "R")]] <- format(
                top,
                scientific = FALSE
            )
            pdat$range[i] <- top
            pdat$maxRange[i] <- top
        }
    }
    pData(parameters(ff)) <- pdat
    keyword(ff)[["$FIL"]] <- paste0(sid, ".fcs")
    ff
}

# ---- write one FCS per sample ----------------------------------------------
rows <- list()
for (i in seq_along(gv)) {
    sid <- rownames(pd)[i]
    ff <- prepare_frame(gv[[i]], sid)
    suppressWarnings(write.FCS(ff, file.path(FCS, paste0(sid, ".fcs"))))
    rows[[length(rows) + 1L]] <- data.frame(
        file = paste0(sid, ".fcs"),
        sample_id = sid,
        patient_id = paste0("patient", pd$Patient[i]),
        # the GvHD grade recorded in the source data
        cohort = paste0("GvHD grade ", as.character(pd$Grade[i])),
        # the acquisition batch: each visit was drawn and measured on another
        # day
        visit = paste0("visit", pd$Visit[i]),
        days = pd$Days[i],
        is_control = FALSE,
        stringsAsFactors = FALSE
    )
}
smap <- do.call(rbind, rows)

# the sample sheet, one row per FCS file; columns are recognised by name
sheet <- smap[, c(
    "file",
    "sample_id",
    "patient_id",
    "is_control",
    "cohort",
    "visit",
    "days"
)]
write.csv(sheet, file.path(OUT, "samples.csv"), row.names = FALSE)

# the same facts in the older form of a sample map
write.csv(smap, file.path(OUT, "sample_map.csv"), row.names = FALSE)

# ---- population specification ----------------------------------------------
# Conventional definitions for these four markers, not adjusted to the data.
writeLines(
    c(
        "# Population specification for the GvHD myeloid panel (CD15, CD45, CD14,",
        "# CD33). Every population is a conjunction of marker directions evaluated",
        "# within the CD45+ parent gate. See \"Populations\" in the Inputs and options article for the syntax.",
        "#",
        "# These are conventional lineage definitions for a four-colour myeloid tube.",
        "# They are declared before the data are examined so that the phenotype,",
        "# threshold-drift and cluster-concordance outputs can contradict them.",
        "#",
        "# No population requires CD45 again. Each is already scored inside the CD45+",
        "# parent, and a second CD45 cut within that parent separates CD45-dim from",
        "# CD45-bright cells, which removes the CD45-dim granulocytes from every",
        "# population that names it.",
        "populations:",
        "  Granulocytes:",
        "    SSC-A: above",
        "    CD15: above",
        "  Monocytes:",
        "    CD14: above",
        "    CD15: below",
        "  CD33 positive myeloid:",
        "    CD33: above",
        "  Lymphocytes:",
        "    SSC-A: below",
        "    CD33: below",
        "    CD14: below",
        "  Myeloid marker negative:",
        "    CD14: below",
        "    CD15: below",
        "    CD33: below",
        "",
        "# Marker intensity read WITHIN an already-defined population, rather than",
        "# used to define one. Scope is declared per block, and the blocks are split so",
        "# that no marker is reported inside a gate its own threshold helped draw:",
        "# testing CD15 within a CD15-positive population returns 100 percent in every",
        "# sample, zero variance and an undefined p-value, which measures the",
        "# definition rather than the biology.",
        "functional_blocks:",
        "  CD33 on gated myeloid subsets:",
        "    markers: [CD33]",
        "    populations: [Granulocytes, Monocytes]",
        "  maturation markers on CD33 positive cells:",
        "    markers: [CD14, CD15]",
        "    populations: [CD33 positive myeloid]",
        "",
        "# A derived quantity: the ratio of two declared populations, tested with the",
        "# same statistics as any abundance. The granulocyte-to-lymphocyte ratio is a",
        "# conventional inflammatory index and is not derivable from either frequency",
        "# alone, because both are percentages of the same parent.",
        "ratios:",
        "  gran_lymph:",
        "    label: \"Granulocyte:lymphocyte ratio\"",
        "    numerator: Granulocytes",
        "    denominator: Lymphocytes"
    ),
    file.path(OUT, "panel.yaml")
)

say("wrote ", nrow(smap), " sample(s) to ", normalizePath(FCS))
say("wrote samples.csv, panel.yaml and sample_map.csv to ", normalizePath(OUT))
message("")
message(
    "cohort: ",
    paste(
        sprintf("%s n=%d", names(table(smap$cohort)), table(smap$cohort)),
        collapse = "; "
    )
)
message(
    "patients: ",
    length(unique(smap$patient_id)),
    "   acquisition batches (visits): ",
    length(unique(smap$visit))
)
message("")
message(
    "NOTE both groups are transplant recipients. The contrast is GvHD grade,"
)
message(
    "     not disease against health. Only one patient has grade 1, and visits"
)
message("     of one patient count as one value, so no difference is tested.")
