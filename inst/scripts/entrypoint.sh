#!/bin/sh
# Runs the cyRAVEN command line, from the package installed in the image or from
# a source tree mounted at $CYRAVEN_SOURCE.
#
#   # installed copy
#   docker run --rm -v "$PWD:/data:ro" -v "$PWD/results:/results" \
#     cyraven:0.99.0 --dir /data ...
#
#   # mounted source tree
#   docker run --rm -v "$PWD:/src:ro" -v "$PWD/results:/results" \
#     -e CYRAVEN_SOURCE=/src \
#     cyraven:0.99.0 --dir /data ...
#
# A mounted source that uses a package the image does not have needs a new image.
#
# Both branches call `Rscript <file> "$@"` and not `Rscript -e`: with `-e`, R adds
# an `--args` that optparse rejects, and the help shows `%prog` in place of the
# program name. For a mounted source the package is loaded through
# R_PROFILE_USER, before the script starts.
set -e

# Singularity and Apptainer pass on the user's variables and home folder. The
# user's own R packages would be loaded in place of those of the image, so they
# are turned off here.
if [ -n "${APPTAINER_CONTAINER}${SINGULARITY_CONTAINER}" ]; then
  export R_HOME=/usr/local/lib/R R_LIBS=/usr/local/lib/R/site-library
  export R_LIBS_SITE=/usr/local/lib/R/site-library R_LIBS_USER=/nonexistent
  export R_PROFILE_USER=/dev/null R_ENVIRON_USER=/dev/null LC_ALL=C.UTF-8
fi

if [ -n "${CYRAVEN_SOURCE}" ]; then
  # pkgload::load_all() loads the mounted source like an installed package and
  # writes nothing to the image's library.
  profile="$(mktemp)"
  cat > "$profile" <<'PROFILE'
local({
  src <- Sys.getenv("CYRAVEN_SOURCE")
  if (!requireNamespace("pkgload", quietly = TRUE))
    stop("CYRAVEN_SOURCE needs the 'pkgload' package in the image", call. = FALSE)
  pkgload::load_all(src, quiet = TRUE, helpers = FALSE)
})
PROFILE
  R_PROFILE_USER="$profile"
  export R_PROFILE_USER
  exec Rscript "${CYRAVEN_SOURCE}/inst/scripts/cyraven.R" "$@"
fi

CYRAVEN_CLI="$(Rscript -e 'cat(system.file("scripts", "cyraven.R", package = "cyRAVEN"))')"
if [ -z "${CYRAVEN_CLI}" ] || [ ! -f "${CYRAVEN_CLI}" ]; then
  echo "cyRAVEN is not installed in this image, and CYRAVEN_SOURCE is unset." >&2
  exit 1
fi
exec Rscript "${CYRAVEN_CLI}" "$@"
