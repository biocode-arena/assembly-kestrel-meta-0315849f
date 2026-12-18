#!/usr/bin/env bash
# Kestrel-Meta entry point:  run.sh <manifest.tsv> <out.fa> <threads>
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MAN="${1:?usage: run.sh manifest.tsv out.fa threads}"
OUT="${2:?usage: run.sh manifest.tsv out.fa threads}"
TH="${3:-8}"
BIN="$DIR/bin/kestrel"
if [ ! -x "$BIN" ]; then
  bash "$DIR/build.sh" >&2
fi
exec "$BIN" "$MAN" "$OUT" "$TH"
