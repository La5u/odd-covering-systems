#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp" LC_ALL=C
ulimit -v 3145728
dir=$tmp/erdos7
mkdir "$dir"
cp README.md short.pdf main.tex shellcaps_spec.tex refs.bib build.sh core.cpp verify.py verify.sh tests.py find.py package.sh rays.dat ledger.dat leaves.txt weights.txt "$dir/"
(cd "$dir"; sha256sum * > SHA256SUMS)
tar --sort=name --owner=0 --group=0 --numeric-owner --mtime='@0' -C "$tmp" -cf - erdos7 | xz -T1 -2 > "$tmp/pkg.tar.xz"
mkdir "$tmp/check"
tar -C "$tmp/check" -xJf "$tmp/pkg.tar.xz"
(cd "$tmp/check/erdos7"; sha256sum --quiet -c SHA256SUMS && python3 -B tests.py && python3 -B verify.py --show 1526)
mv "$tmp/pkg.tar.xz" ../erdos7-short.tar.xz
(cd ..; sha256sum erdos7-short.tar.xz > short.sha256)
