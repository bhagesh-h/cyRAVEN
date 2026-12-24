# Checks of the PNG files that every figure test uses.
#
# A helper, because testthat runs each test file in its own environment. The
# PNG header is read directly, so the package `png` is not needed.

# IHDR is the first chunk and has a fixed layout, so the fields below sit at
# known offsets: 8-byte signature, 4-byte length, 4-byte type, then width,
# height, bit depth and colour type.
png_header <- function(path) {
    con <- file(path, "rb")
    on.exit(close(con), add = TRUE)
    sig <- readBin(con, "raw", 8L)
    if (!identical(sig[1:4], as.raw(c(0x89, 0x50, 0x4E, 0x47)))) {
        stop("not a PNG: ", path)
    }
    readBin(con, "raw", 8L) # chunk length + "IHDR"
    w <- readBin(con, "integer", 1L, size = 4L, endian = "big")
    h <- readBin(con, "integer", 1L, size = 4L, endian = "big")
    readBin(con, "raw", 1L) # bit depth
    ct <- as.integer(readBin(con, "raw", 1L))
    list(width = w, height = h, colour_type = ct)
}

# TRUE when the background of the figure is opaque: the alpha value of the top
# left pixel, which is background. The colour type alone does not tell. R writes
# RGBA (type 6) on macOS for every figure, and a palette (type 3) on Linux for a
# figure with few colours, transparent or not. The first pixel is stored
# unchanged because no pixel comes before it.
png_opaque <- function(path) {
    b <- readBin(path, "raw", file.size(path))
    depth <- as.integer(b[25L])
    colour_type <- as.integer(b[26L])
    at <- 9L
    idat <- list()
    alpha <- raw(0)
    while (at < length(b)) {
        n <- readBin(b[at + 0:3], "integer", size = 4L, endian = "big")
        type <- rawToChar(b[at + 4:7])
        if (type == "IDAT") {
            idat[[length(idat) + 1L]] <- b[at + 7L + seq_len(n)]
        } else if (type == "tRNS") {
            alpha <- b[at + 7L + seq_len(n)]
        }
        at <- at + n + 12L
    }
    if (colour_type != 6L && !length(alpha)) {
        return(TRUE)
    }
    # byte 1 is the filter of the row, the pixel follows
    px <- memDecompress(do.call(c, idat), type = "gzip")
    if (colour_type == 6L) {
        return(px[5L] == as.raw(255L))
    }
    if (colour_type != 3L) {
        stop("one transparent colour without a palette: ", path)
    }
    # colours after the end of the alpha table are opaque
    i <- bitwShiftR(as.integer(px[2L]), 8L - depth) + 1L
    i > length(alpha) || alpha[i] == as.raw(255L)
}

# A smaller side means that a row or panel has collapsed.
FLOOR_PX <- 150L
# The largest size safe_ggsave() allows; the device fails above it.
CEIL_PX <- 30000L

expect_figure_contract <- function(path, label) {
    expect_true(file.exists(path), info = paste(label, "was not written"))
    hdr <- png_header(path)
    expect_true(
        png_opaque(path),
        info = paste(label, "has a transparent background")
    )
    expect_gte(hdr$width, FLOOR_PX)
    expect_gte(hdr$height, FLOOR_PX)
    expect_lte(hdr$width, CEIL_PX)
    expect_lte(hdr$height, CEIL_PX)
    invisible(hdr)
}
