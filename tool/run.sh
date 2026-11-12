#!/bin/sh
set -eu
if [ "$#" -ne 3 ]; then
    echo "Usage: run.sh <genome.fna> <out.gff3> <threads>" >&2
    exit 2
fi
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$HERE/caller" ]; then
    "$HERE/build.sh"
fi
exec "$HERE/caller" "$1" "$2" "$3" "$HERE/prior.txt" "$HERE/codon_prior.txt"
