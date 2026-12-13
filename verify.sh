#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp" OMP_NUM_THREADS=1
ulimit -v 3145728
ulimit -c 0
unset PYTHONOPTIMIZE
g++ -pipe -std=c++20 -O3 -march=native -fopenmp core.cpp -o "$tmp/check" &&
python3 -Bu verify.py --binary "$tmp/check" --lanes "${DIRECT_LANES:-1}" "$@"
