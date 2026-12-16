# =============================================================================
# THE WHOLE DOCUMENTATION SITE AS ONE PDF
# =============================================================================
#
# WHY THIS EXISTS. The site is six chapters that are read in an order, and a
# reader who wants the whole thing -- to read offline, to hand to a collaborator,
# to attach to a submission -- has no way to get it. Six browser prints
# produce six files with six sets of page numbers and no cross-references.
#
# WHAT IT PRODUCES. `cyRAVEN-manual.pdf` in docs/, one chapter per site page, in
# the reading order the navbar uses rather than alphabetically. The site links to
# it, so it is downloadable from the same place it is generated.
#
# HOW IT ASSEMBLES. Every vignette is knitted to markdown FIRST, in the package's
# own environment, so the chunks that evaluate (statistics, pipeline) run exactly
# as they do for the site. The markdown files are then concatenated with a
# preamble and rendered once by pandoc. Rendering each vignette separately and
# merging PDFs would lose the continuous page numbering and the single table of
# contents, which are the two reasons to want one file.
#
# WHY THE HEADINGS ARE SHIFTED. Each vignette starts its own headings at `#`.
# Concatenated unchanged that yields six level-one headings and no chapter
# structure, so every `#` in a vignette body is pushed down one level and the
# chapter title is inserted above it. The article's own title becomes the
# chapter.

CHAPTERS <- c(
  # Reading order, matching the navbar. "README" is the quick start from the
  # README (from "## Quick start" up to "## Documentation"), the site's home page.
  # The text above "## Quick start" is the introduction, a chapter of its own.
  "README"          = "Quick start",
  "cyRAVEN"         = "Inputs and options",
  "about"           = "About cyRAVEN",
  "advanced"        = "Advanced",
  "gallery"         = "Gallery",
  "limitations"     = "Limitations",
  "flow-cytometry"  = "Flow cytometry terms")

pkg_root <- normalizePath(".", winslash = "/")
vig_dir  <- file.path(pkg_root, "vignettes")
out_dir  <- file.path(pkg_root, "docs")
work     <- file.path(tempdir(), "manual")
dir.create(work, showWarnings = FALSE, recursive = TRUE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressMessages(library(cyRAVEN))

# Figures land beside the markdown, and pandoc resolves relative paths from the
# document's directory, so knitting happens with the working directory set to
# vignettes/ and the images are copied next to the assembled file.
strip_yaml <- function(lines) {
  if (length(lines) && grepl("^---\\s*$", lines[1])) {
    close_at <- which(grepl("^---\\s*$", lines))[2]
    if (!is.na(close_at)) lines <- lines[-seq_len(close_at)]
  }
  lines
}

# Push every heading down one level so the chapter title is the only `#`.
# Fenced code blocks are skipped: a shell comment `# 1. write the cohort` is not
# a heading, and demoting it would corrupt the command.
demote <- function(lines) {
  # SHIFT BY WHAT THE CHAPTER ACTUALLY USES. The chapters open their sections at
  # `##`, not `#`, so a fixed one-level push put every section at level 3 under
  # a level-1 chapter, left level 2 empty, and numbered them 1.0.1, 1.0.2. The
  # shallowest heading outside a code fence is moved to level 2, directly under
  # the chapter, and everything else keeps its distance from it.
  in_fence <- FALSE
  is_h <- logical(length(lines))
  for (i in seq_along(lines)) {
    if (grepl("^\\s*```", lines[i])) { in_fence <- !in_fence; next }
    is_h[i] <- !in_fence && grepl("^#{1,6} ", lines[i])
  }
  if (!any(is_h)) return(lines)
  top <- min(nchar(sub("^(#+) .*$", "\\1", lines[is_h])))
  shift <- max(0L, 2L - top)
  if (shift > 0L)
    lines[is_h] <- paste0(strrep("#", shift), lines[is_h])
  lines
}

# CROSS-REFERENCES BECOME INTERNAL LINKS. The articles link to each other by
# file name -- "see the [Advanced chapter](advanced.html)" -- which is
# correct on the site and dead in a PDF, where advanced.html does not exist.
# There are around sixty of them. Each is rewritten to the anchor pandoc will
# generate for that chapter's heading, so the link jumps to the chapter instead
# of failing.
#
# The slug rule is pandoc's own: lowercase, drop everything that is not
# alphanumeric, space or hyphen, then spaces to hyphens. Implemented here rather
# than guessed at, because a wrong slug is a link that silently goes nowhere.
slug <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9 -]", "", x)
  gsub(" +", "-", trimws(x))
}
ANCHOR <- stats::setNames(paste0("#", vapply(CHAPTERS, slug, character(1))),
                          paste0(names(CHAPTERS), ".html"))

relink <- function(lines) {
  for (html in names(ANCHOR)) {
    # Any fragment on the end is dropped: it names a section anchor from the
    # other page, which is not the anchor that section has here.
    pat <- sprintf("\\]\\(%s(#[^)]*)?\\)", gsub("[.]", "[.]", html))
    lines <- gsub(pat, sprintf("](%s)", ANCHOR[[html]]), lines)
  }
  lines
}

# RAW <img> BECOMES A MARKDOWN IMAGE. knitr emits an HTML <img> tag rather than
# markdown whenever a chunk sets out.width, which the worked-example article does
# on every one of its chunks. pandoc passes raw HTML through untouched and then
# DROPS it when the target is LaTeX, so that chapter came out with all 22 of its
# figures missing and no warning anywhere -- the text still read as though the
# figures were there.
#
# The alt attribute becomes the caption. These alt texts are full descriptive
# sentences written for screen readers, which is exactly what a figure caption
# should say, and without one a PDF figure is an unlabelled picture.
unhtml_img <- function(lines) {
  has <- grepl("<img ", lines, fixed = TRUE)
  if (!any(has)) return(lines)
  lines[has] <- vapply(lines[has], function(ln) {
    src <- sub('.*<img[^>]*src="([^"]*)".*', "\\1", ln)
    alt <- if (grepl('alt="', ln)) sub('.*alt="([^"]*)".*', "\\1", ln) else ""
    if (identical(src, ln)) return(ln)   # not an img after all, leave alone
    sprintf("![%s](%s)", alt, src)
  }, character(1), USE.NAMES = FALSE)
  lines
}

# KNITR'S FIGURE WRAPPER IS REMOVED. A chunk with fig.alt and no fig.cap is
# emitted as a <div class="figure"> holding the image and a caption paragraph
# that reads "plot of chunk <label>". That is knitr's placeholder for a caption
# nobody wrote, and all 47 figures in the manual had one printed under them:
# "plot of chunk donors-not-cells", in the finished book, under a figure whose
# real caption was already there.
#
# It also broke the layout. pandoc reads the wrapper as a Div, which puts the
# image in a block list of its own, and page-fit.lua looks at the block ABOVE a
# figure to find the heading that titles it. Through a Div it finds the top of
# the Div instead, so no figure in the manual was bound to its own heading.
#
# Line-based, because the wrapper is, and paired rather than by pattern: only a
# </div> that closes a figure div this saw open is removed, so a div from
# anywhere else survives intact.
unwrap_figure <- function(lines) {
  keep <- rep(TRUE, length(lines))
  open <- FALSE
  for (i in seq_along(lines)) {
    if (grepl('^<div class="figure', lines[i])) {
      open <- TRUE
      keep[i] <- FALSE
    } else if (open && grepl("^</div>\\s*$", lines[i])) {
      open <- FALSE
      keep[i] <- FALSE
    } else if (open && grepl('^<p class="caption">.*</p>\\s*$', lines[i])) {
      keep[i] <- FALSE
    }
  }
  lines[keep]
}

# NAVIGATION SECTIONS ARE DROPPED FROM THE BOOK. "See also", "Where to go next"
# and "Further reading" are lists of links to other articles. On the site they
# are how a reader moves between pages. In a single document those pages are
# already chapters, sitting in the reading order the list is recommending, so the
# section tells the reader to go where they are about to arrive anyway and its
# links point at chapters rather than at anything new.
#
# Dropped from the heading to the next heading of the same or higher level, which
# is the section's real extent. Only these three titles, matched whole: a section
# merely mentioning "see also" in its prose keeps it.
NAV_TITLES <- c("see also", "where to go next", "further reading")

drop_nav <- function(lines) {
  is_h <- grepl("^#{1,6} ", lines)
  # Level read straight off each line. regmatches() returns only the elements
  # that matched, so it does not line up with `lines` and every level after the
  # first heading would be read from the wrong one.
  lvl <- ifelse(is_h, nchar(sub("^(#{1,6}) .*$", "\\1", lines)), NA_integer_)
  ttl <- ifelse(is_h, tolower(trimws(sub("^#{1,6} ", "", lines))), NA_character_)
  drop <- rep(FALSE, length(lines))
  i <- 1L
  while (i <= length(lines)) {
    if (is_h[i] && !is.na(ttl[i]) && ttl[i] %in% NAV_TITLES) {
      j <- i + 1L
      while (j <= length(lines) && !(is_h[j] && lvl[j] <= lvl[i])) j <- j + 1L
      drop[i:(j - 1L)] <- TRUE
      i <- j
    } else i <- i + 1L
  }
  lines[!drop]
}

body <- character(0)
for (nm in names(CHAPTERS)) {
  if (nm == "README") {
    rd <- readLines(file.path(pkg_root, "README.md"), warn = FALSE)
    from <- match("## Quick start", rd); to <- match("## Documentation", rd)
    intro <- rd[(match("</div>", rd) + 1L):(from - 1L)]
    body <- c(body, "", "# Introduction", "", relink(intro), "")
    txt <- rd[from:(to - 1L)]
    txt <- relink(demote(txt))
    body <- c(body, "", paste("#", CHAPTERS[[nm]]), "", txt, "")
    message("  chapter: ", CHAPTERS[[nm]], " (", length(txt), " lines)")
    next
  }
  rmd <- file.path(vig_dir, paste0(nm, ".Rmd"))
  if (!file.exists(rmd)) {
    message("  SKIP ", nm, ": no such vignette")
    next
  }
  md <- file.path(work, paste0(nm, ".md"))
  old <- setwd(vig_dir); on.exit(setwd(old), add = TRUE)
  knitr::knit(rmd, output = md, quiet = TRUE)
  setwd(old)
  txt <- readLines(md, warn = FALSE)
  txt <- relink(unhtml_img(unwrap_figure(demote(drop_nav(strip_yaml(txt))))))
  # No \clearpage here: a chapter starts its own page, and page-fit.lua has to
  # close the two columns before the chapter title. A \clearpage between the
  # columns and the title would be issued inside them.
  body <- c(body, "", paste("#", CHAPTERS[[nm]]), "", txt, "")
  message("  chapter: ", CHAPTERS[[nm]], " (", length(txt), " lines)")
}

# Figures produced by the evaluated chunks, the worked example's rendered PNGs,
# and the concept illustrations, all resolved relative to the assembled document.
# `images` is the one the vignettes reference by a relative path in
# include_graphics, so leaving it out silently drops every explanatory diagram
# from the manual while the surrounding text still describes them.
for (d in c("figure", "figures", "images")) {
  src <- file.path(vig_dir, d)
  if (dir.exists(src)) file.copy(src, work, recursive = TRUE)
}
if (dir.exists(file.path(work, "figure")))
  file.copy(file.path(work, "figure"), work, recursive = TRUE)

version <- as.character(read.dcf(file.path(pkg_root, "DESCRIPTION"))[1, "Version"])
header <- c(
  "---",
  'title: "cyRAVEN"',
  'subtitle: "Per-sample gating and donor-level statistics for flow, spectral and mass cytometry"',
  sprintf('author: "Version %s"', version),
  sprintf('date: "%s"', format(Sys.Date(), "%d %B %Y")),
  "output:",
  "  pdf_document:",
  "    toc: true",
  "    toc_depth: 2",
  "    number_sections: true",
  "    latex_engine: xelatex",
  "    includes:",
  "      in_header:",
  sprintf("        - %s", file.path(work, "preamble.tex")),
  sprintf("        - %s", file.path(work, "titlepage.tex")),
  # 8pt, from extsizes: the standard classes stop at 10pt. preamble.tex sets
  # the text face at 96%, 7.7pt, which in Bricolage Grotesque reads at about
  # the size of 9pt Times: the size of a two-column journal page.
  "documentclass: extreport",
  "fontsize: 8pt",
  # A4 IN TWO COLUMNS. An A5 page read well on a phone but showed the text
  # large on a desk, which is where a manual of this length is read. Two
  # columns on A4 keep each line at about 56 characters, the length that reads
  # comfortably, at the smaller size. preamble.tex sets the columns up and
  # page-fit.lua decides what spans both.
  "geometry: a4paper, top=16mm, bottom=18mm, left=14mm, right=14mm, headsep=5mm, footskip=8mm",
  "colorlinks: true",
  "linkcolor: RavenText",
  "urlcolor: RavenText",
  "toccolor: RavenInk",
  "---",
  "")

# The title page follows the website's home page: the logo, the name in the
# display cut, one line in charcoal saying what it is, "User manual", and the
# version. Written per build because the version and date change.
writeLines(c(
  "\\makeatletter",
  "\\renewcommand{\\maketitle}{\\begin{titlepage}\\raggedright",
  "  \\vspace*{30mm}",
  "  \\IfFileExists{logo.png}{\\includegraphics[width=32mm]{logo.png}\\par\\vspace{10mm}}{}",
  "  {\\cydisplay\\fontsize{46}{46}\\selectfont cyRAVEN\\par}",
  "  \\vspace{6mm}",
  "  {\\fontsize{15}{19}\\selectfont\\color{RavenCharcoal} Per-sample gating and donor-level statistics",
  "   for flow, spectral and mass cytometry\\par}",
  "  \\vspace{3mm}",
  "  {\\fontsize{10.5}{14}\\selectfont\\color{RavenMuted} User manual\\par}",
  "  \\vfill",
  sprintf("  {\\fontsize{9}{12}\\selectfont\\color{RavenMuted} Version %s \\textperiodcentered\\ %s\\par", version,
          format(Sys.Date(), "%d %B %Y")),
  "  \\smallskip https://bhagesh-h.github.io/cyRAVEN\\par}",
  "\\end{titlepage}}",
  "\\makeatother"), file.path(work, "titlepage.tex"))

manual_md <- file.path(work, "manual.md")
writeLines(c(header, body), manual_md)
file.copy(file.path(pkg_root, "pkgdown", "manual", "preamble.tex"), work,
          overwrite = TRUE)
file.copy(file.path(pkg_root, "pkgdown", "manual", "page-fit.lua"), work,
          overwrite = TRUE)
# The typefaces. preamble.tex loads them from fonts/ beside the document, by
# file name, because TeX Live ships neither.
file.copy(file.path(pkg_root, "pkgdown", "manual", "fonts"), work,
          recursive = TRUE, overwrite = TRUE)
logo <- file.path(pkg_root, "man", "figures", "logo.png")
if (file.exists(logo)) file.copy(logo, work, overwrite = TRUE)

# ABSOLUTE PATHS, NOT setwd. This ran correctly when the script was the top-level
# program and failed under source() from the CI wrapper with "The file 'manual.md'
# does not exist", after all sixteen chapters had knitted: the render was reading
# a relative path against a working directory that was not the one the file had
# just been written to. Every path handed to render is now absolute, so the
# working directory at the moment of the call stops being load-bearing.
#
# knit_root_dir and intermediates_dir are pinned to the same place for the same
# reason: pandoc resolves the images and the Lua filter relative to where it runs,
# and leaving that implicit is what broke.
message("  rendering: ", manual_md, " (exists: ", file.exists(manual_md), ")")
rmarkdown::render(
  manual_md,
  output_file = "cyRAVEN-manual.pdf",
  output_dir = work,
  knit_root_dir = work,
  intermediates_dir = work,
  # The Lua filter sizes every table's columns to the page and keeps each table
  # and figure with the heading above it. It has to be a filter rather than a
  # preamble setting because the column widths come from the content of each
  # table, which only the document knows; see page-fit.lua.
  output_options = list(
    pandoc_args = c(paste0("--lua-filter=",
                           file.path(work, "page-fit.lua")))),
  quiet = TRUE)

file.copy(file.path(work, "cyRAVEN-manual.pdf"),
          file.path(out_dir, "cyRAVEN-manual.pdf"), overwrite = TRUE)
size_mb <- round(file.size(file.path(out_dir, "cyRAVEN-manual.pdf")) / 1024^2, 1)
message("wrote docs/cyRAVEN-manual.pdf (", size_mb, " MB, ",
        length(CHAPTERS), " chapters)")
