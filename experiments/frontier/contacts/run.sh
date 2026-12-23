#!/usr/bin/env bash
# Run from the repository root. Everything written here stays under build/.
set -eu
src=experiments/frontier/contacts
bin=build/contact
out="$bin/reproduced"
mkdir -p "$out"
grep -E '  (build/wave/check-(7986-54|7927-243)\.trials|experiments/frontier/search-results/engine/late/(7986-54|7927-243)\.txt)$' \
    experiments/frontier/fragments/INPUTS.sha256 | sha256sum --check
for name in check_grid measure prices profile requests time batches; do
    "${CXX:-g++}" -std=c++20 -O3 -DNDEBUG -fopenmp -march=native -Wall -Wextra -Wpedantic \
        -Isrc "$src/$name.cpp" -o "$bin/$name"
done
"$bin/check_grid"
for family in A B; do
    stem="$out/$family"
    "$bin/measure" "$family" 65536 > "$stem.measure.csv"
    "$bin/prices" "$family" 65536 > "$stem.prices.csv"
    "$bin/profile" "$family" > "$stem.profile.csv"
    "$bin/requests" "$family" > "$stem.requests.csv"
    "$bin/time" "$family" 32 11 1024 5 standard whole small split sides > "$stem.memo.csv"
    "$bin/time" "$family" 32 17 1024 3 standard native joint > "$stem.chain.csv"
    "$bin/batches" "$family" > "$stem.batches.csv"
    "$bin/time" "$family" 1 0 1024 2 standard native > "$stem.full.csv"
done
python3 -B "$src/report.py" "$out"
