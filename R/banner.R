#' The text logo shown above the command-line help
#'
#' The crow and the name are read from `inst/banner.txt`, a character
#' rendering of `man/figures/logo.png`. The last line, the version, is added
#' here from the installed package, so it follows `Version:` in DESCRIPTION
#' without editing the file. It is centred under the name, which is the last
#' six lines of the file.
#' @param version the version to show; by default that of the installed package.
#' @return character vector, one element per line; empty if the file is missing.
#' @keywords internal
cyraven_banner <- function(
    version = as.character(utils::packageVersion("cyRAVEN"))
) {
    f <- system.file("banner.txt", package = "cyRAVEN")
    if (!nzchar(f)) {
        return(character(0))
    }
    art <- readLines(f, warn = FALSE)
    name <- utils::tail(art[nzchar(trimws(art))], 6L)
    lo <- min(nchar(name) - nchar(sub("^ +", "", name)))
    hi <- max(nchar(name))
    tag <- paste("version", version)
    c(art, paste0(strrep(" ", max(0L, (lo + hi - nchar(tag)) %/% 2L)), tag))
}
