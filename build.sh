#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp"
ulimit -v 3145728
nice -n 15 latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir="$tmp" main.tex > "$tmp/build.log" 2>&1 || { tail -30 "$tmp/build.log"; exit 1; }
if grep -E 'undefined|Overfull|multiply defined|Rerun to get' "$tmp/main.log"; then exit 1; fi
grep 'Output written' "$tmp/main.log"
cp "$tmp/main.pdf" short.pdf
