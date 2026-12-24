# Container image for cyRAVEN
#
# The versions are fixed. UMAP and the density estimates behind the gates depend
# on the versions of uwot, R and BLAS, so another version can change the results
# of a run with the same --seed. rocker/r-ver:4.4.3 fixes R and the date of the
# CRAN packages; BIOC_VERSION below fixes Bioconductor.
#
# Versions in this image, printed by the check at the end of the build:
#   R 4.4.3, Bioconductor 3.20, flowCore 2.18.0 (with the fix below), uwot 0.2.3
#   data.table 1.17.0, ggplot2 3.5.2, patchwork 1.3.0, viridisLite 0.4.2
#   scales 1.3.0, yaml 2.3.10, optparse 1.7.5, hexbin 1.28.5
#   flowClust 3.44.0 (for contour: conditions)
#   SingleCellExperiment 1.28.1 (for --export-catalyst)
#
# Reference spectra: AutoSpectral's libraries of dyes and instruments are in
# /opt/cyraven/reference-spectra and are used without an option
# (CYRAVEN_REFERENCE_SPECTRA below). They belong to AutoSpectral (Dr Cytometer,
# AGPL-3.0-or-later), are downloaded during the build from the commit named
# below, and come with their licence. They are not part of the cyRAVEN source.
#
# pandoc is not in the image, because no run uses it. To render R Markdown with
# the R of the image, build with --build-arg WITH_PANDOC=1.
#
# Build, from the package root (the folder holding DESCRIPTION):
#   docker build -f inst/scripts/Dockerfile -t cyraven:0.99.0 .
#
# Run, with the data folder and the results folder mounted:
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
# Two stages: the builder compiles the packages on rocker/r-ver. The final image
# is Ubuntu 24.04 with R and the installed packages copied in, without headers,
# documentation and static archives, and with the system packages whose shared
# libraries the compiled code uses.
#
# Smaller image without PeacoQC (--peacoqc is then unavailable):
#   docker build -f inst/scripts/Dockerfile --build-arg WITH_PEACOQC=0 -t cyraven:slim .
#
# To run a changed source tree without a new build, mount it and set
# CYRAVEN_SOURCE (see entrypoint.sh):
#     -v "$PWD:/src:ro" -e CYRAVEN_SOURCE=/src
# A new build is needed when the source uses a package the image does not have.

FROM rocker/r-ver:4.4.3 AS builder

ARG WITH_PEACOQC=1
# Bioconductor release for R 4.4.
ENV BIOC_VERSION=3.20 \
    OMP_NUM_THREADS=4 \
    LANG=C.UTF-8

# System libraries the R packages compile against:
#   libxml2      -> XML (Bioconductor)
#   libpng/freetype/fontconfig -> png and systemfonts: PNG output
#   libglpk      -> igraph
#   zlib/bz2/lzma-> compressed FCS files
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

# Only DESCRIPTION is copied before the packages are installed, so a change in
# R/ does not install them again.
COPY DESCRIPTION inst/scripts/install_deps.R /opt/cyraven/

# install_deps.R reads the packages from DESCRIPTION.
RUN Rscript -e "install.packages('BiocManager', repos='https://cloud.r-project.org'); \
                BiocManager::install(version=Sys.getenv('BIOC_VERSION'), ask=FALSE, update=FALSE)" \
 && CYRAVEN_SKIP_PEACOQC=$([ "$WITH_PEACOQC" = "0" ] && echo 1 || echo 0) \
    Rscript /opt/cyraven/install_deps.R

# flowCore 2.18.0 with one upstream fix. Its getSpilloverFromFlowFrame() fails
# under R 4.2 or later on a $SPILLOVER keyword held as a matrix, so flowCore
# cannot apply a Gating-ML gate declared compensation-ref="FCS", such as an
# --export-gates file. See patch_flowcore.R.
COPY inst/scripts/patch_flowcore.R /opt/cyraven/
RUN Rscript /opt/cyraven/patch_flowcore.R

# AutoSpectral's reference spectra, from one commit. Only the data folder and
# the licence are kept.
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

# Remove what only a compiler needs: headers, documentation, static archives,
# and symbols in shared objects. R's message translations go too. RProtoBufLib's
# lib/libprotobuf*.so stays, because flowCore does not load without it.
RUN find /usr/local/lib/R -type d \( -name include -o -name doc -o -name html \) -prune -exec rm -rf {} + \
 && find /usr/local/lib/R -name '*.a' -type f -delete \
 && rm -rf /usr/local/lib/R/library/translations \
 && find /usr/local/lib/R -name '*.so*' -type f -exec strip --strip-unneeded {} + 2>/dev/null || true

# List the system packages that own the shared libraries the compiled code uses.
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

# uwot and data.table use every core unless OMP_NUM_THREADS is set. Change it
# with `-e OMP_NUM_THREADS=8` or with --threads. The three R_*_USER variables
# keep the user's own R set-up out when the image is converted for Singularity
# (see entrypoint.sh).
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

# Test the image during the build: the option parser, every package the command
# line uses, reading and writing FCS, PNG output and UMAP.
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

# Results are written to /results. /data is a folder to bind to when the image
# is converted for Singularity.
RUN mkdir -p /data /results
VOLUME ["/results"]
WORKDIR /work

# entrypoint.sh runs the installed package, or a mounted source tree when
# CYRAVEN_SOURCE is set.
ENTRYPOINT ["/opt/cyraven/entrypoint.sh"]
CMD ["--help"]
