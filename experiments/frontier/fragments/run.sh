#!/usr/bin/env bash
# Read-only measurements, no dependency on the solver or new trajectories.
set -euo pipefail
cd "$(dirname "$0")/../../.."
src=experiments/frontier/fragments
scratch=${1:-build/fragment-audit}
out=${2:-$scratch/results}
threads=${FRAGMENT_THREADS:-12}
if [[ ! $threads =~ ^([1-9]|1[0-6])$ ]]; then
    echo 'Set FRAGMENT_THREADS to a number from 1 through 16.' >&2
    exit 2
fi
export OMP_NUM_THREADS=$threads OMP_THREAD_LIMIT=$threads OMP_DYNAMIC=false
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$scratch" "$out"
sha256sum --check --quiet "$src/INPUTS.sha256"

for source in "$src"/*.cpp; do
    program=$(basename "$source" .cpp)
    echo "Building $program"
    "${CXX:-g++}" -std=c++20 -O3 -DNDEBUG -march=native -fopenmp \
        -Wall -Wextra -Wpedantic "$source" -o "$scratch/$program"
done

analyze() {
    local program=$1
    shift
    echo "Measuring $program $*"
    "$scratch/$program" "$@"
}

analyze test
mapfile -t ships < <(awk '$2 ~ /^build\/wave\/ships\/.*\.rows$/ {print $2}' "$src/INPUTS.sha256")
analyze complete "$out" "${ships[@]}"
analyze example "$out" build/wave/ships/b36s245-3c8-w20even-span2120.rows
analyze observed "$out"
for s in E20 O25 O21 A12 L27; do
    analyze import "$src/sources.tsv" build/wave "$scratch" "$out" "$s"
    analyze domains "$scratch/$s.bin" "$out/$s"
    for program in descendants families causal changes propagate implications; do
        analyze "$program" "$scratch" "$out" "$s"
    done
done

analyze bursts "$scratch" "$out"
for program in predict reaction; do
    analyze "$program" "$scratch" "$out/E20.$program.csv"
done
analyze prefixes "$scratch" "$out/prefixes.csv"
analyze reuse "$scratch/E20.bin" "$out/E20.reuse.csv"
analyze irregular "$scratch" "$out" E20
for s in A B; do
    for program in families causal changes peel frame flips faces seams irregular switch policy pack overlap; do
        analyze "$program" "$scratch" "$out" "$s"
    done
done
python3 "$src/check_corner.py" "$out"
analyze outcomes "$out"
analyze interaction "$out/interaction.csv"
for s in A B pool controlA controlB; do
    analyze clauses "$out" "$s" 4
    analyze semantic "$out" "$s"
done
for horizon in 16 40; do
    # Each partition holds its own copy of the encoded dataset.
    OMP_NUM_THREADS=$((threads > 4 ? 4 : threads)) analyze partitions "$out" "$horizon"
done
analyze semantic "$out" global "$scratch/E20.bin"
python3 "$src/verify_results.py" "$out"
python3 "$src/report.py" "$out"
