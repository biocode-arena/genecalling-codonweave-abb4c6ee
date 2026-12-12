#!/bin/sh
set -eu
D=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ "$#" -ne 3 ]; then
    echo "usage: run.sh genome.fna out.gff3 threads" >&2
    exit 2
fi
if [ ! -x "$D/caller" ]; then
    "$D/build.sh"
fi
exec "$D/caller" "$1" "$2" "$3"
