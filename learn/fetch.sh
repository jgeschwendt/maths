#!/usr/bin/env bash
# Cremona's allgens files for conductors below $2 × 10 000 into the directory $1, each fetched once.
# Downloaded files are data: run.py parses them and nothing executes them.
set -euo pipefail
dir=$1
blocks=$2
mkdir -p "$dir"
for ((i = 0; i < blocks; i++)); do
  name=$(printf 'allgens.%05d-%05d' $((i * 10000)) $((i * 10000 + 9999)))
  [[ -s $dir/$name ]] || curl -fsSL -o "$dir/$name" "https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/$name"
done
