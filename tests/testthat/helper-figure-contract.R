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

# Colour type 6 is RGBA, which is how a figure acquires a transparent
# background; 2 is RGB, 3 is a palette, 0 is greyscale, all opaque.
OPAQUE_TYPES <- c(0L, 2L, 3L)
# A smaller side means that a row or panel has collapsed.
FLOOR_PX <- 150L
# The largest size safe_ggsave() allows; the device fails above it.
CEIL_PX <- 30000L

expect_figure_contract <- function(path, label) {
    expect_true(file.exists(path), info = paste(label, "was not written"))
    hdr <- png_header(path)
    expect_true(
        hdr$colour_type %in% OPAQUE_TYPES,
        info = paste0(
            label,
            ": colour type ",
            hdr$colour_type,
            " (6 = RGBA, i.e. a transparent background)"
        )
    )
    expect_gte(hdr$width, FLOOR_PX)
    expect_gte(hdr$height, FLOOR_PX)
    expect_lte(hdr$width, CEIL_PX)
    expect_lte(hdr$height, CEIL_PX)
    invisible(hdr)
}
