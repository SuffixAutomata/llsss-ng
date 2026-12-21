#!/bin/bash
set -eu
cd "$(dirname "$0")/../.."
dir=experiments/frontier
out=build/frontier
python3 -B "$dir/ships.py" "$out"
g++ -Isrc -fopenmp -O3 -march=native -std=c++20 "$dir/probe.cpp" -o "$out/probe"
tail -n +2 "$out/cases.csv" | while IFS=, read -r id rest; do
  echo "$id"
  "$out/probe" "$out/$id.rows" 11 8192 0 >"$out/$id.raw"
  if [[ "$id" == b36s245-3c8-* ]]; then
    "$out/probe" "$out/$id.rows" 11 8192 5 >>"$out/$id.raw"
  fi
done
python3 -B "$dir/report.py" "$out"
python3 -B "$dir/summary.py" "$out/results"
python3 -B "$dir/check.py" "$out"
cp "$out/cases.csv" "$out/results/cases.csv"
