#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 4 ]; then
    echo "Usage: $0 <reads.bam> <ref.fa> <out.vcf> <threads>" >&2
    exit 1
fi

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$DIR/build/helixcall"

if [ ! -x "$BIN" ]; then
    "$DIR/build.sh"
fi

exec "$BIN" "$1" "$2" "$3" "$4"
