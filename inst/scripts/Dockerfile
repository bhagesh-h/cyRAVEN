# =============================================================================
# Reproducible environment for cyRAVEN
# =============================================================================
#
# WHY A PINNED BASE, NOT r-base:latest
#   The analysis calls uwot (stochastic embedding) and derives every gate from a
#   kernel density estimate. Both are sensitive to their own version and to the
#   BLAS underneath them: the same --seed on a different uwot gives a visually
#   similar but numerically different embedding, and a different density
#   implementation can move a gate threshold, which changes the population
#   frequencies you would publish. `latest` would silently re-roll all of that on
#   a rebuild months from now.
#
#   rocker/r-ver:4.4.3 pins R itself AND sets a dated CRAN snapshot (Posit Package
#   Manager), so install.packages() resolves to the versions current at that R
#   release rather than today's. Bioconductor is pinned separately below, because
#   flowCore comes from Bioconductor and follows its own release cycle.
#
# VERSIONS THIS IMAGE REPRODUCES (the environment the pipeline was validated in,
# as the build-time check below prints them):
#   R 4.4.3 . Bioconductor 3.20 . flowCore 2.18.0 (with the fix below) . uwot 0.2.3
#   data.table 1.17.0 . ggplot2 3.5.2 . patchwork 1.3.0 . viridisLite 0.4.2
#   scales 1.3.0 . yaml 2.3.10 . optparse 1.7.5 . hexbin 1.28.5
#   flowClust 3.44.0 (the t-mixture behind contour: conditions)
#   SingleCellExperiment 1.28.1 (the object --export-catalyst writes)
#
# WHAT ELSE IS IN THE IMAGE, SO A RUN NEEDS NOTHING FROM THE HOST
#   reference spectra
#                AutoSpectral's dye and instrument spectrum libraries, in
#                /opt/cyraven/reference-spectra. A run uses them without being
#                told to (CYRAVEN_REFERENCE_SPECTRA below). They are
#                AutoSpectral's (Dr Cytometer, AGPL-3.0-or-later), downloaded
#                at build time from the commit pinned below and shipped with
#                their licence; they are not part of the cyRAVEN source.
#   pandoc is NOT in the image: no run uses it, and it is 199 MB. To render R
#   Markdown with the R in the image, build with --build-arg WITH_PANDOC=1.
#
# BUILD (from the package root -- the directory holding DESCRIPTION):
#   docker build -f inst/scripts/Dockerfile -t cyraven:0.99.0 .
#
# RUN -- mount the data directory and write results back out. Nothing is baked
# into the image: no FCS file, no patient table, no cohort name.
#   docker run --rm \
#     -v "$PWD:/data:ro" \
#     -v "$PWD/results:/results" \
#     cyraven:0.99.0 \
#     --dir /data --recursive \
#     --config /data/config_cohorts.yaml \
#     --sample-map /data/sample_map.csv \
#     --patient-table /data/patient_table.csv \
#     --outdir /results
#
#   On Windows PowerShell replace "$PWD" with "${PWD}".
#
# TWO STAGES. The builder compiles everything on rocker/r-ver (compilers, -dev
# headers). The runtime image is plain Ubuntu 24.04 with R and the installed
# library copied in, trimmed of headers, documentation and static archives and
# stripped, plus exactly the shared-library packages that `ldd` finds the
# compiled code linked against (resolved with dpkg -S in the builder). Same
# compiled code, so a run reproduces the single-stage image's results. The
# source tree is not shipped.
#
# SLIM BUILD WITHOUT PEACOQC (--peacoqc then unavailable):
#   docker build -f inst/scripts/Dockerfile --build-arg WITH_PEACOQC=0 -t cyraven:slim .
#
# ITERATING WITHOUT REBUILDING THE IMAGE
#   The command above runs the copy of cyRAVEN installed at build time. Set
#   CYRAVEN_SOURCE to a mounted checkout and the entrypoint loads that source
#   tree instead, so routine edits need no rebuild:
#     -v "$PWD:/src:ro" -e CYRAVEN_SOURCE=/src
#   See entrypoint.sh. A rebuild is still needed if the source starts requiring a
#   package this image does not have.
# -----------------------------------------------------------------------------

FROM rocker/r-ver:4.4.3 AS builder

ARG WITH_PEACOQC=1
# Bioconductor release matching R 4.4.x. Pinning this is what keeps flowCore from
# drifting on a rebuild.
ENV BIOC_VERSION=3.20 \
    OMP_NUM_THREADS=4 \
    LANG=C.UTF-8

# System libraries the R packages compile against. Each one is here because a
# package needs it; `ldd` over every installed shared object found nothing
# linking libtiff, libjpeg, harfbuzz, fribidi, HDF5, libcurl or OpenSSL (ragg is
# not installed; Rhdf5lib bundles its own HDF5), so those are not installed.
#   libxml2      -> XML (Bioconductor stack)
#   libpng/freetype/fontconfig -> png and systemfonts: PNG output
#   libglpk      -> igraph
#   zlib/bz2/lzma-> compressed FCS payloads
RUN apt-get update && apt-get install -y --no-install-recommends \
        libxml2-dev \
        libpng-dev \
        libfreetype6-dev \
        zlib1g-dev \
        libbz2-dev \
        liblzma-dev \
        libglpk-dev \
        libfontconfig1-dev \
        fonts-dejavu-core \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/cyraven

# Copy ONLY the dependency declaration before installing anything. The dependency
# layer is the expensive one; keeping the analysis code out of it means editing
# R/ does not rebuild every dependency.
COPY DESCRIPTION inst/scripts/install_deps.R /opt/cyraven/

# install_deps.R reads Imports/Suggests straight out of DESCRIPTION rather than
# repeating the list, so the image can never install a different set of packages
# than the package declares.
RUN Rscript -e "install.packages('BiocManager', repos='https://cloud.r-project.org'); \
                BiocManager::install(version=Sys.getenv('BIOC_VERSION'), ask=FALSE, update=FALSE)" \
 && CYRAVEN_SKIP_PEACOQC=$([ "$WITH_PEACOQC" = "0" ] && echo 1 || echo 0) \
    Rscript /opt/cyraven/install_deps.R

# flowCore 2.18.0 with one upstream fix. Its getSpilloverFromFlowFrame() fails
# under R 4.2 or later on a $SPILLOVER keyword held as a matrix, which is how
# read.FCS() stores it, so flowCore cannot apply a Gating-ML gate declared
# compensation-ref="FCS", such as an --export-gates file. The fix (upstream
# 903b5b3) is in Bioconductor devel only. See patch_flowcore.R.
COPY inst/scripts/patch_flowcore.R /opt/cyraven/
RUN Rscript /opt/cyraven/patch_flowcore.R

# AutoSpectral's reference spectra, pinned to one commit so a rebuild ships the
# same libraries. Only the data folder and the licence are kept.
ARG AUTOSPECTRAL_COMMIT=7dd19e4b176327638610d6f2bb20c897b8c2e8a7
ADD https://codeload.github.com/DrCytometer/AutoSpectral/tar.gz/${AUTOSPECTRAL_COMMIT} /tmp/autospectral.tar.gz
RUN mkdir -p /opt/cyraven/reference-spectra /tmp/as \
 && tar -xzf /tmp/autospectral.tar.gz -C /tmp/as --strip-components=1 \
 && cp /tmp/as/inst/extdata/*.csv /opt/cyraven/reference-spectra/ \
 && cp /tmp/as/LICENSE.md /opt/cyraven/reference-spectra/LICENSE-AutoSpectral.md \
 && printf '%s\n' "AutoSpectral reference spectrum libraries (inst/extdata)" \
      "source: https://github.com/DrCytometer/AutoSpectral" \
      "commit: ${AUTOSPECTRAL_COMMIT}" \
      "licence: AGPL-3.0-or-later, see LICENSE-AutoSpectral.md" \
      > /opt/cyraven/reference-spectra/SOURCE.txt \
 && rm -rf /tmp/as /tmp/autospectral.tar.gz

# The package itself, installed from source.
COPY . /opt/cyraven/src
RUN R CMD INSTALL --no-multiarch --with-keep.source /opt/cyraven/src \
 && cp /opt/cyraven/src/inst/scripts/entrypoint.sh /opt/cyraven/entrypoint.sh \
 && chmod +x /opt/cyraven/entrypoint.sh

# Trim what only a compiler needs: headers, documentation, static archives. R's
# message translations go too; the image runs in English.
# Shared objects are stripped of symbols. RProtoBufLib's lib/libprotobuf*.so
# stays: flowCore will not load without it.
RUN find /usr/local/lib/R -type d \( -name include -o -name doc -o -name html \) -prune -exec rm -rf {} + \
 && find /usr/local/lib/R -name '*.a' -type f -delete \
 && rm -rf /usr/local/lib/R/library/translations \
 && find /usr/local/lib/R -name '*.so*' -type f -exec strip --strip-unneeded {} + 2>/dev/null || true

# The runtime needs exactly the system packages owning the shared libraries the
# compiled code links. Found here, where dpkg knows every file.
RUN { find /usr/local/lib/R -name '*.so*' -type f; echo /usr/local/lib/R/bin/exec/R; } \
      | xargs ldd 2>/dev/null | awk '/=> \//{print $3}' | sort -u > /tmp/libs.txt \
 && while read -r f; do \
      dpkg -S "$f" 2>/dev/null || dpkg -S "$(readlink -f "$f")" 2>/dev/null \
        || dpkg -S "/usr$f" 2>/dev/null || dpkg -S "${f#/usr}" 2>/dev/null || echo "UNOWNED: $f" >&2; \
    done < /tmp/libs.txt | grep -v '^diversion by' | sed 's/: \/.*//' | tr ',' '\n' \
      | sed 's/^ *//; s/:.*//' | sort -u > /opt/cyraven/runtime-packages.txt \
 && cat /opt/cyraven/runtime-packages.txt

# =============================================================================
FROM ubuntu:24.04

LABEL org.opencontainers.image.title="cyRAVEN" \
      org.opencontainers.image.description="Per-sample gating and donor-level statistics for flow, spectral and mass cytometry" \
      org.opencontainers.image.source="https://github.com/bhagesh-h/cyRAVEN" \
      org.opencontainers.image.licenses="GPL-3.0-or-later"

# uwot/data.table are OpenMP-threaded. Left unset they grab every core on the
# host. The three R_*_USER variables matter when the image is converted for
# Singularity, which shows the user's home to the container (see entrypoint.sh).
# Override at run time with `-e OMP_NUM_THREADS=8` or the pipeline's own
# --threads. LANG avoids missing-locale warnings that look like data problems.
ENV BIOC_VERSION=3.20 \
    OMP_NUM_THREADS=4 \
    LANG=C.UTF-8 \
    TZ=UTC \
    CYRAVEN_REFERENCE_SPECTRA=/opt/cyraven/reference-spectra \
    R_LIBS_USER=/nonexistent \
    R_PROFILE_USER=/dev/null \
    R_ENVIRON_USER=/dev/null

ARG WITH_PANDOC=0

COPY --from=builder /opt/cyraven/runtime-packages.txt /opt/cyraven/runtime-packages.txt
RUN apt-get update \
 && xargs -a /opt/cyraven/runtime-packages.txt apt-get install -y --no-install-recommends \
 && apt-get install -y --no-install-recommends fonts-dejavu-core fontconfig tzdata ca-certificates \
        libreadline8t64 $([ "$WITH_PANDOC" = "1" ] && echo pandoc) \
 && rm -rf /var/lib/apt/lists/*

COPY --from=builder /usr/local/lib/R /usr/local/lib/R
COPY --from=builder /usr/local/bin/R /usr/local/bin/Rscript /usr/local/bin/
COPY --from=builder /opt/cyraven/entrypoint.sh /opt/cyraven/entrypoint.sh
COPY --from=builder /opt/cyraven/reference-spectra /opt/cyraven/reference-spectra

# Verify the image actually works at BUILD time, so a broken image fails here
# instead of an hour into someone's analysis. --help exercises the full option
# parser and every dependency the CLI touches.
RUN Rscript "$(Rscript -e "cat(system.file('scripts','cyraven.R',package='cyRAVEN'))")" --help > /dev/null \
 && Rscript -e "for (p in c('cyRAVEN','flowCore','uwot','data.table','ggplot2', \
                            'patchwork','viridisLite','scales','yaml','optparse','hexbin', \
                            'FlowSOM','edgeR','flowClust','SingleCellExperiment')) \
                  cat(sprintf('%-12s %s\n', p, as.character(packageVersion(p))))" \
 && Rscript -e "if (requireNamespace('PeacoQC', quietly = TRUE)) cat('PeacoQC     ', as.character(packageVersion('PeacoQC')), '\n') else cat('PeacoQC      not installed\n')" \
 && Rscript -e "cat('flowCore patch:', packageDescription('flowCore')\$cyRAVENPatch, '\n')" \
 && test -s /opt/cyraven/reference-spectra/fluorophore_database.csv \
 && ls /opt/cyraven/reference-spectra \
 && Rscript -e "x <- flowCore::flowFrame(matrix(rnorm(2000), ncol = 2, dimnames = list(NULL, c('A','B')))); \
                f <- tempfile(fileext = '.fcs'); flowCore::write.FCS(x, f); \
                stopifnot(nrow(flowCore::read.FCS(f)) == 1000L); \
                png(tempfile(fileext = '.png'), type = 'cairo'); plot(1); dev.off(); \
                u <- uwot::umap(matrix(rnorm(3000), ncol = 3), n_neighbors = 10); cat('runtime self-check ok\n')"

# Results are written here by default; mount over it to get them on the host.
# /data is there to bind to when the image is converted for Singularity.
RUN mkdir -p /data /results
VOLUME ["/results"]
WORKDIR /work

# ENTRYPOINT resolves which copy of the package to run at container-start time
# (see entrypoint.sh): the installed one by default, or a mounted source tree
# when CYRAVEN_SOURCE is set.
ENTRYPOINT ["/opt/cyraven/entrypoint.sh"]
CMD ["--help"]
