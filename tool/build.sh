#!/usr/bin/env bash
# Compile Kestrel-Meta.  All build output stays inside this directory.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
CXX=${CXX:-g++}
FLAGS="-O3 -std=c++17 -march=x86-64-v2 -fno-strict-aliasing -pthread -Wall -Wno-unused-variable"
# shellcheck disable=SC2086
$CXX $FLAGS -o bin/kestrel src/*.cpp 2>&1 | grep -v "^$" || true
if [ ! -x bin/kestrel ]; then
  echo "build failed" >&2
  exit 1
fi
echo "built bin/kestrel" >&2
