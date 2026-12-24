# Expected spreading from the fluorochromes of the panel
#
# spreading_pairs.csv measures spreading in the stained cells. This file shows
# what the spectra of the panel predict. Fluorochromes with similar spectra
# spread into each other when unmixed (Mage et al. 2026, cited in spreading.R).
#
# The measures are those of AutoSpectral (Burton et al. 2025, bioRxiv
# 10.1101/2025.10.27.684855), implemented here: the cosine similarity between
# each pair of reference spectra; the hotspot matrix sqrt(|ginv(similarity)|),
# whose off-diagonal entries grow with the noise that one fluorochrome adds to
# another; and the complexity index, the condition number sigma_max / sigma_min
# of the spectra. They were checked against cosine.similarity(),
# calculate.hotspot.matrix() and calculate.condition.number() of AutoSpectral
# 1.9.0 on a 26-colour ID7000 panel (see NEWS).
#
# The spectra are not part of this package, because AutoSpectral's libraries and
# its fluorophore database are under AGPL-3. They are read from the extdata
# folder of an installed AutoSpectral or from a folder with the same files
# (--reference-spectra). Library spectra apply to one instrument configuration;
# the output says "expected, from library spectra".

#' Normalise a fluorochrome name for matching
#' @param x character
#' @return character, lower case with spaces, dots, dashes, underscores and
#'   brackets removed
#' @keywords internal
fluor_key <- function(x) gsub("[][ ._()-]", "", tolower(trimws(x)))

#' Fluorochrome named by each channel
#'
#' From `$PnN` with the area/height suffix and Sony's brackets removed
#' (`[[RB613]]-A` -> `RB613`), else from the part of `$PnS` after a colon
#' (`CD14 : BUV661 - Area`), matched against the fluorophore database's name and
#' synonym columns.
#'
#' @param channels `$PnN` values
#' @param descs `$PnS` values, same length, or NULL
#' @param db the fluorophore database (data.frame with `fluorophore` and
#'   `synonym*` columns)
#' @return data.frame: channel, candidate, fluorophore (NA when unmatched)
#' @keywords internal
channel_fluorochromes <- function(channels, descs = NULL, db) {
    syn <- c("fluorophore", grep("^synonym", names(db), value = TRUE))
    keys <- do.call(
        rbind,
        lapply(syn, function(cn) {
            data.frame(
                key = fluor_key(db[[cn]]),
                fluorophore = db$fluorophore,
                stringsAsFactors = FALSE
            )
        })
    )
    keys <- keys[nzchar(keys$key) & !is.na(keys$key) & !duplicated(keys$key), ]
    # flowCore's make.names() form of `[[RB613]]-A` is `X..RB613..A`.
    cand_n <- sub(
        "[-.]?[AH]$",
        "",
        gsub("\\[|\\]", "", sub("^X(?=[.])", "", channels, perl = TRUE))
    )
    cand_n <- gsub("^[.]+|[.]+$", "", cand_n)
    cand_s <- if (is.null(descs)) {
        rep(NA_character_, length(channels))
    } else {
        ifelse(
            grepl(":", descs),
            trimws(sub(
                "\\s+-\\s+(Area|Height|Width)$",
                "",
                sub("^[^:]*:", "", descs)
            )),
            NA_character_
        )
    }
    look <- function(c) keys$fluorophore[match(fluor_key(c), keys$key)]
    f <- look(cand_n)
    miss <- is.na(f) & !is.na(cand_s)
    f[miss] <- look(cand_s[miss])
    data.frame(
        channel = channels,
        candidate = ifelse(!is.na(cand_s), cand_s, cand_n),
        fluorophore = f,
        stringsAsFactors = FALSE
    )
}

#' Read AutoSpectral's reference spectra for one cytometer
#'
#' @param dir directory holding `fluorophore_database.csv` and
#'   `<instrument>_spectral_reference_library.csv`; NULL looks in AutoSpectral's
#'   installed extdata, then in the folder named by the environment variable
#'   `CYRAVEN_REFERENCE_SPECTRA`, which the container images set to their copy
#' @param cytometer the files' `$CYT`, e.g. `LE-ID7000E`
#' @return list(db, spectra = matrix fluorophore x detector, instrument), or a
#'   list with `reason` when nothing usable was found
#' @examples
#' # the folder layout of AutoSpectral's library, with invented spectra
#' dir <- tempfile("library")
#' dir.create(dir)
#' write.csv(
#'     data.frame(
#'         fluorophore = c("APC", "Alexa Fluor 700", "PE"),
#'         synonym1 = c("", "AF700", "")
#'     ),
#'     file.path(dir, "fluorophore_database.csv"),
#'     row.names = FALSE
#' )
#' spectra <- data.frame(
#'     c("APC", "Alexa Fluor 700", "PE"),
#'     c(0, 0, 1),
#'     c(1, 0.3, 0),
#'     c(0.6, 1, 0)
#' )
#' names(spectra) <- c("", "CH1-A", "CH2-A", "CH3-A")
#' write.csv(
#'     spectra,
#'     file.path(dir, "ID7000_spectral_reference_library.csv"),
#'     row.names = FALSE
#' )
#' ref <- read_reference_spectra(dir, "ID7000")
#' ref$spectra
#' @export
read_reference_spectra <- function(dir = NULL, cytometer = NA_character_) {
    if (is.null(dir) || !nzchar(dir)) {
        dir <- system.file("extdata", package = "AutoSpectral")
        if (!nzchar(dir)) {
            dir <- Sys.getenv("CYRAVEN_REFERENCE_SPECTRA")
        }
        if (!nzchar(dir)) {
            return(list(
                reason = paste(
                    "no reference spectra: AutoSpectral is not installed and",
                    "--reference-spectra was not given"
                )
            ))
        }
    }
    dbf <- file.path(dir, "fluorophore_database.csv")
    if (!file.exists(dbf)) {
        return(list(reason = paste0("no fluorophore_database.csv in ", dir)))
    }
    libs <- list.files(dir, pattern = "_spectral_reference_library[.]csv$")
    inst <- sub("_spectral_reference_library[.]csv$", "", libs)
    hit <- inst[vapply(
        inst,
        function(i) grepl(i, cytometer %||% "", ignore.case = TRUE),
        logical(1)
    )]
    if (!length(hit)) {
        return(list(
            reason = paste0(
                "no reference library for cytometer '",
                cytometer,
                "' in ",
                dir,
                " (libraries: ",
                paste(inst, collapse = ", "),
                ")"
            )
        ))
    }
    hit <- hit[which.max(nchar(hit))]
    lib <- utils::read.csv(
        file.path(dir, paste0(hit, "_spectral_reference_library.csv")),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    sp <- as.matrix(lib[, -1, drop = FALSE])
    rownames(sp) <- lib[[1]]
    list(
        db = utils::read.csv(
            dbf,
            check.names = FALSE,
            stringsAsFactors = FALSE
        ),
        spectra = sp,
        instrument = hit
    )
}

#' Moore-Penrose pseudo-inverse from the singular value decomposition
#'
#' Singular values below `tol` times the largest are treated as zero, the rule
#' MASS::ginv() uses, so the hotspot matrix equals AutoSpectral's without a
#' dependency on MASS.
#' @param X numeric matrix
#' @param tol relative tolerance
#' @return the pseudo-inverse
#' @keywords internal
pseudo_inverse <- function(X, tol = sqrt(.Machine$double.eps)) {
    s <- svd(X)
    keep <- s$d > max(tol * s$d[1L], 0)
    if (!any(keep)) {
        return(array(0, dim(X)[2:1]))
    }
    s$v[, keep, drop = FALSE] %*%
        ((1 / s$d[keep]) * t(s$u[, keep, drop = FALSE]))
}

#' Cosine similarity, hotspot matrix and condition number of a set of spectra
#'
#' @param spectra matrix, one row per fluorochrome, one column per detector
#' @return list(similarity, hotspot, condition_number)
#' @keywords internal
spectral_metrics <- function(spectra) {
    s <- as.matrix(spectra)
    nrm <- sqrt(rowSums(s^2) + 1e-9)
    sim <- (s %*% t(s)) / outer(nrm, nrm)
    hot <- sqrt(abs(pseudo_inverse(sim)))
    dimnames(hot) <- dimnames(sim)
    d <- svd(s)$d
    list(similarity = sim, hotspot = hot, condition_number = max(d) / min(d))
}

#' Expected spreading from the panel's reference spectra
#'
#' Maps each marker's channel to a fluorochrome, takes that fluorochrome's
#' reference spectrum for the files' cytometer, and computes the similarity,
#' hotspot and complexity index AutoSpectral computes.
#'
#' @param channels `$PnN` of the marker channels
#' @param markers marker names, same length
#' @param descs `$PnS` of the same channels, or NULL
#' @param ref output of [read_reference_spectra()]
#' @return list(pairs, unmatched, condition_number, instrument, n_matched), or
#'   list(reason) when fewer than two fluorochromes match
#' @examples
#' # invented spectra; `dir` can also be a copy of AutoSpectral's library
#' dir <- tempfile("library")
#' dir.create(dir)
#' write.csv(
#'     data.frame(
#'         fluorophore = c("APC", "Alexa Fluor 700", "PE"),
#'         synonym1 = c("", "AF700", "")
#'     ),
#'     file.path(dir, "fluorophore_database.csv"),
#'     row.names = FALSE
#' )
#' spectra <- data.frame(
#'     c("APC", "Alexa Fluor 700", "PE"),
#'     c(0, 0, 1),
#'     c(1, 0.3, 0),
#'     c(0.6, 1, 0)
#' )
#' names(spectra) <- c("", "CH1-A", "CH2-A", "CH3-A")
#' write.csv(
#'     spectra,
#'     file.path(dir, "ID7000_spectral_reference_library.csv"),
#'     row.names = FALSE
#' )
#' ref <- read_reference_spectra(dir, "ID7000")
#' r <- panel_spectral_complexity(
#'     c("APC-A", "AF700-A", "PE-A"),
#'     c("CD19", "CD8", "CD3"),
#'     ref = ref
#' )
#' r$pairs
#' r$condition_number
#' @export
panel_spectral_complexity <- function(channels, markers, descs = NULL, ref) {
    if (!is.null(ref$reason)) {
        return(ref)
    }
    # Extracted autofluorescence channels carry no fluorochrome to look up.
    af <- is_autofluorescence_channel(markers) |
        is_autofluorescence_channel(channels)
    channels <- channels[!af]
    markers <- markers[!af]
    if (!is.null(descs)) {
        descs <- descs[!af]
    }
    cf <- channel_fluorochromes(channels, descs, ref$db)
    cf$marker <- markers
    cf$in_library <- !is.na(cf$fluorophore) &
        cf$fluorophore %in% rownames(ref$spectra)
    um <- cf[
        !cf$in_library,
        c("marker", "channel", "candidate", "fluorophore"),
        drop = FALSE
    ]
    um$reason <- ifelse(
        is.na(um$fluorophore),
        "not in the fluorophore database",
        paste("no", ref$instrument, "library spectrum")
    )
    ok <- cf[cf$in_library & !duplicated(cf$fluorophore), , drop = FALSE]
    if (nrow(ok) < 2L) {
        return(list(
            reason = "fewer than two of the panel's fluorochromes have a library spectrum",
            unmatched = um
        ))
    }
    m <- spectral_metrics(ref$spectra[ok$fluorophore, , drop = FALSE])
    ij <- which(upper.tri(m$similarity), arr.ind = TRUE)
    pairs <- data.frame(
        marker_a = ok$marker[ij[, 1]],
        fluorophore_a = ok$fluorophore[ij[, 1]],
        marker_b = ok$marker[ij[, 2]],
        fluorophore_b = ok$fluorophore[ij[, 2]],
        cosine_similarity = round(m$similarity[ij], 4),
        hotspot = round(m$hotspot[ij], 4),
        stringsAsFactors = FALSE
    )
    pairs <- pairs[order(-pairs$hotspot), , drop = FALSE]
    rownames(pairs) <- NULL
    list(
        pairs = pairs,
        unmatched = um,
        condition_number = round(m$condition_number, 2),
        instrument = ref$instrument,
        n_matched = nrow(ok)
    )
}
