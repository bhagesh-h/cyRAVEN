#!/bin/bash
# Copies the package from the branch source to the branch main, as one new
# commit. Bioconductor reads main, the default branch, and accepts only package
# code there. Run by workflows/R-CMD-check.yaml after a merge into source.
#
#   .github/update-main.sh COMMIT            # COMMIT: the commit of source to copy
#   .github/update-main.sh COMMIT --replace  # also over a commit made by hand
#
# The two branches have separate histories, so main is not merged but written.
# Do not edit main by hand: change dev, then merge dev into source.
set -euo pipefail
src=$(git rev-parse --verify "$1^{commit}")

# Folders and files at the top level that belong to the package.
package=" .BBSoptions .Rbuildignore .gitignore DESCRIPTION LICENSE NAMESPACE NEWS.md R README.md data inst longtests man src tests vignettes "

# Left out: the website, the workflows, and the files that build the container.
left_out=(
  .dockerignore
  .github
  CITATION.cff
  PIPELINE.md
  _pkgdown.yml
  air.toml
  logo
  pkgdown
  vignettes/figures
  vignettes/gallery.Rmd
  inst/scripts/Dockerfile
  inst/scripts/cyraven.def
  inst/scripts/dockerhub-overview.md
  inst/scripts/entrypoint.sh
  inst/scripts/install_deps.R
)

git fetch --quiet origin source main
main=$(git rev-parse origin/main)

if [ "$(git rev-parse origin/source)" != "$src" ]; then
  echo "source has a newer commit; its own run updates main"
  exit 0
fi

# A commit on main that this script did not write would be undone by the next
# copy, so stop. The first commit of main has no "Source-commit" line.
last=$(git log -1 --format='%(trailers:key=Source-commit,valueonly)' "$main")
if [ -z "$last" ] && [ "${2:-}" != "--replace" ] &&
   git rev-parse --quiet --verify "$main^" > /dev/null; then
  echo "The last commit on main was not made by this script:"
  git log -1 --format='  %h %an: %s' "$main"
  echo "Bring its change into dev and source, then run this script with --replace."
  exit 1
fi

GIT_INDEX_FILE=$(mktemp -u); export GIT_INDEX_FILE
trap 'rm -f "$GIT_INDEX_FILE"' EXIT
git read-tree "$src"
git rm -r --cached --quiet --ignore-unmatch -- "${left_out[@]}"

# A new file or folder at the top level needs a decision.
for f in $(git ls-files | cut -d/ -f1 | sort -u); do
  if [[ "$package" != *" $f "* ]]; then
    echo "$f is in neither list of .github/update-main.sh; add it to one"
    exit 1
  fi
done

tree=$(git write-tree)
if [ "$tree" = "$(git rev-parse "$main^{tree}")" ]; then
  echo "main already has this package"
  exit 0
fi

# The commits since the last copy that changed the package. The first commit of
# main was made from df12cf98.
last=$(git log --format='%(trailers:key=Source-commit,valueonly)' "$main" |
       awk 'NF && !s { s = $0 }
            END { print s ? s : "df12cf983091c7aaa04845fb6ee30d68086bd097" }')
changes=$(git log --no-merges --reverse --format='- %s' "$last..$src" -- . \
  "${left_out[@]/#/:(exclude)}")
version=$(git show "$src:DESCRIPTION" | sed -n 's/^Version: *//p')

GIT_AUTHOR_NAME=$(git log -1 --format=%an "$src"); export GIT_AUTHOR_NAME
GIT_AUTHOR_EMAIL=$(git log -1 --format=%ae "$src"); export GIT_AUTHOR_EMAIL
export GIT_COMMITTER_NAME="github-actions[bot]"
export GIT_COMMITTER_EMAIL="41898282+github-actions[bot]@users.noreply.github.com"
new=$(git commit-tree "$tree" -p "$main" \
  -m "Update the package, version $version" -m "$changes" -m "Source-commit: $src")
git push origin "$new:refs/heads/main"
git diff --stat "$main" "$new"
