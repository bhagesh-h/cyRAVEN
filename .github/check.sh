#!/bin/bash
# R CMD check of the package mounted at /src. Run by workflows/R-CMD-check.yaml
# inside the cyRAVEN image; fails on an ERROR or a WARNING.
#
#   check.sh        # the regular check, with tests/
#   check.sh long   # only the tests in longtests/, with the options Bioconductor
#                   # uses for them once a week (.BBSoptions asks for it)
set -eo pipefail
# A suggested package may be missing: cyRAVEN is written to run without them.
export _R_CHECK_FORCE_SUGGESTS_=false
# Test files run in parallel (DESCRIPTION), one process per core.
TESTTHAT_CPUS=$(nproc); export TESTTHAT_CPUS

# R writes the results of both folders to cyRAVEN.Rcheck/tests.
options=()
if [ "${1:-}" = long ]; then
  options=(--test-dir=longtests --no-codoc --no-examples --check-subdirs=no)
fi

R CMD build --no-build-vignettes --no-manual /src
if ! R CMD check --no-manual --ignore-vignettes "${options[@]}" cyRAVEN_*.tar.gz; then
  cat cyRAVEN.Rcheck/00install.out cyRAVEN.Rcheck/tests/*.Rout.fail 2>/dev/null || true
  exit 1
fi
tail -n 8 cyRAVEN.Rcheck/tests/testthat.Rout
if grep -q 'WARNING$' cyRAVEN.Rcheck/00check.log; then
  echo "R CMD check gave a WARNING, see above"
  exit 1
fi
