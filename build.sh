#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname "$0")"
mkdir -p build
cp src/engine.c build/
cd build
R CMD SHLIB --preclean engine.c
# GMP is used only for exceptional argument pairs. Build both libraries
# for production. A quick local check may explicitly opt out.
if [[ ${FAST_ONLY:-0} != 1 ]]; then
    cp ../src/wide.c .
    PKG_LIBS="-lgmp" R CMD SHLIB --preclean wide.c
fi
