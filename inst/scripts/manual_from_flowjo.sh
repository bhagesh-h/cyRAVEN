#!/usr/bin/env bash
# Manual gates of a FlowJo workspace as one 0/1 column per population and event,
# for cyRAVEN's --manual-membership.
#
#   manual_from_flowjo.sh workspace.wsp output_folder file1.fcs [file2.fcs ...]
#
# Runs GateLab (MIT licence, https://github.com/david-priest/GateLab) at a fixed
# commit inside a node:20 container. Needs Docker and, for the first download,
# an internet connection. Nothing is installed on this computer and the data do
# not leave it.
#
# GateLab's notes are printed. Compare counts.csv's `events` with
# `flowjo_events`: cyRAVEN leaves out populations where they differ by more than
# 0.5% of the parent.
set -euo pipefail
COMMIT=430b0551fc56c56ede155faf070d14db44248059
if [ "$#" -lt 3 ]; then sed -n '2,6p' "$0" | cut -c3-; exit 2; fi
wsp=$(realpath "$1"); out=$(realpath -m "$2"); shift 2
[ -e "$out" ] && { echo "$out exists already" >&2; exit 1; }
mkdir -p "$out"
mounts=(-v "$wsp:/in/workspace.wsp:ro")
for f in "$@"; do mounts+=(-v "$(realpath "$f"):/in/fcs/$(basename "$f"):ro"); done
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e COMMIT="$COMMIT" \
  -e NODE_OPTIONS=--max-old-space-size=8192 "${mounts[@]}" -v "$out:/out" node:20 bash -euc '
  git init -q /tmp/gatelab && cd /tmp/gatelab
  git fetch -q --depth 1 https://github.com/david-priest/GateLab.git "$COMMIT"
  git checkout -q FETCH_HEAD
  npm ci --ignore-scripts --no-audit --no-fund >/tmp/npm.log 2>&1 || { tail -20 /tmp/npm.log; exit 1; }
  npm run -s headless -- --gating /in/workspace.wsp --membership csv --allow-partial \
    --out /out/manual /in/fcs/*.[fF][cC][sS]'
mv "$out"/manual/* "$out"/ && rmdir "$out/manual"
echo "wrote $out: use it with --manual-membership $out --manual-map map.csv"
