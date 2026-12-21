#!/bin/sh
# Usage: run.sh <proteomes.tar> <out.tsv> <threads>
set -eu
if [ "$#" -ne 3 ]; then
    echo "usage: run.sh <proteomes.tar> <out.tsv> <threads>" >&2
    exit 1
fi
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$DIR/orthologs_bin" ] || [ "$DIR/orthologs.cpp" -nt "$DIR/orthologs_bin" ]; then
    sh "$DIR/build.sh"
fi
exec "$DIR/orthologs_bin" "$1" "$2" "$3"
