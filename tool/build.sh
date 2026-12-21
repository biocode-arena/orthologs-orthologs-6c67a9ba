#!/bin/sh
# Build the orthologs binary inside this directory.
set -eu
cd "$(dirname "$0")"
if command -v g++ >/dev/null 2>&1; then
    CXX=g++
elif command -v c++ >/dev/null 2>&1; then
    CXX=c++
else
    echo "error: no C++ compiler found" >&2
    exit 1
fi
"$CXX" -O3 -std=c++17 -fopenmp -o orthologs_bin orthologs.cpp
