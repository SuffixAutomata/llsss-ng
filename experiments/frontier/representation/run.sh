#!/usr/bin/env bash
# Read only archived paths. No solver invocation, checkpoint advancement
# or testing of an unrecorded branch. Stages use the same scratch area.
set -euo pipefail
cd "$(dirname "$0")/../../.."
src=experiments/frontier/representation
inputs=experiments/frontier/fragments
ref=experiments/frontier/search-results/representation
d=${REPRESENTATION_DIR:-build/representation}
out="$d/tables"
index="$d/index"
threads=${REPRESENTATION_THREADS:-8}
if [[ ! $threads =~ ^([1-9]|1[0-6])$ ]]; then
    echo 'Set REPRESENTATION_THREADS to a number from 1 through 16.' >&2
    exit 2
fi
export REPRESENTATION_DIR="$d"
export OMP_NUM_THREADS="$threads" OMP_THREAD_LIMIT="$threads" OMP_DYNAMIC=false
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$out" "$index"
series=(E20 O21 A12 L27 O25)
all=(standalone ship_weights inputs probes weights predictions volumes lineage scheduling proofs filters strips languages ranks cuts neighborhoods lists storage generic explorer verify)
if (( $# == 0 )); then set -- "${all[@]}"; fi

# One build process or one measurement at a time. Recompile per requested
# stage to avoid reusing a binary built with different solver headers.
compile_programs() {
    local name
    for name in "$@"; do
        local flags=()
        if [[ $name == generic ]]; then flags=(-l:liblz4.so.1 -l:libzstd.so.1); fi
        "${CXX:-g++}" -std=c++20 -O3 -DNDEBUG -march=native -fopenmp -Isrc \
            -Wall -Wextra -Wpedantic "$src/$name.cpp" "${flags[@]}" -o "$d/$name"
    done
}
measure() {
    local program=$1
    shift
    echo "  $program $*" >&2
    "$d/$program" "$@"
}
analyze_tables() {
    local script
    for script in "$@"; do
        echo "  $script.py" >&2
        python3 -B "$src/$script.py" "$out"
    done
}
for stage in "$@"; do
    echo "[$(date -u +%T)] $stage" >&2
    case "$stage" in
    standalone)
        python3 -B experiments/frontier/ships.py "$d/ships"
        compile_programs phase_check price_check nonmonotone block_check grid_check
        for name in phase_check price_check nonmonotone block_check grid_check; do
            measure "$name" > "$out/$name.csv"
        done
        analyze_tables geometry support obligations
        ;;
    ship_weights)
        compile_programs mass_rows
        measure mass_rows "$out/mass_examples.csv" "$d"/ships/*.rows > "$out/mass_rows.csv"
        analyze_tables mass_windows
        ;;
    inputs)
        # Use the original manifest for the relevant saved inputs only.
        awk '$2 !~ /\/ships\// && $2 !~ /\.csv$/ { print }' "$inputs/INPUTS.sha256" | sha256sum --check --quiet
        "${CXX:-g++}" -std=c++20 -O3 -DNDEBUG -march=native -fopenmp \
            -Wall -Wextra -Wpedantic "$inputs/import.cpp" -o "$d/import"
        for s in "${series[@]}"; do
            measure import "$inputs/sources.tsv" build/wave "$index" "$index" "$s"
        done
        ;;
    probes)
        compile_programs record features
        for f in A B; do
            measure record "$f" > "$out/$f.record.csv"
            measure features "$f"
        done
        ;;
    weights)
        compile_programs mass_cost mass_order mass_prefix mass_tickets grid_tape
        for name in mass_cost mass_order mass_prefix mass_tickets; do
            measure "$name" A B > "$out/$name.csv"
        done
        measure grid_tape --details "$out" A B > "$out/grid_tape.csv"
        analyze_tables mass_outcomes
        ;;
    predictions)
        compile_programs long bound history trajectory stop classes
        for f in A B; do
            measure classes "$f" > "$out/$f.classes.csv"
            measure stop "$f"
        done
        measure trajectory > "$out/ship.csv"
        for s in E20 O21 O25; do
            measure long "$s" "$index"
            measure bound "$s" "$index"
        done
        measure history "$index"
        analyze_tables ranking transfer value budget
        ;;
    volumes)
        compile_programs mass_archive descendant
        measure mass_archive "$index" 1 O21 O25 E20 > "$out/mass_archive.csv"
        measure descendant "$index" "$out/grid_tips.csv" O21 O25 E20 > "$out/descendant.csv"
        analyze_tables motion passage grid_archive
        ;;
    lineage)
        analyze_tables lineage ties
        ;;
    scheduling)
        compile_programs overtake
        for f in A B; do measure overtake "$f" "$out/$f"; done
        analyze_tables retention
        ;;
    proofs)
        compile_programs census prove subsumption
        for f in A B; do
            for name in census prove subsumption; do measure "$name" "$f" "$out/$f"; done
        done
        ;;
    filters)
        compile_programs escape
        for f in A B; do
            measure escape "$f" random > "$out/$f.escape.csv"
            cp "$d/$f.descendants.csv" "$out/"
            for mode in structured equal repeat; do
                measure escape "$f" "$mode" > "$out/$f.$mode.csv"
            done
        done
        analyze_tables propagation
        ;;
    strips)
        compile_programs strip overlap intervals codes query
        for f in A B; do
            measure strip "$f" "$out/$f"
            measure overlap "$f"
        done
        for name in intervals codes query; do measure "$name" "$out"; done
        ;;
    languages)
        compile_programs free partial legal rectangular
        for f in A B; do
            for p in kept lag all; do measure free "$f" "$p" "$out/$f.$p"; done
            for p in kept lag; do measure rectangular "$f" "$p" "$out/$f.$p"; done
            for name in partial legal; do measure "$name" "$f" "$out/$f"; done
        done
        ;;
    ranks)
        compile_programs blocks thin
        for f in A B; do
            for pop in kept all lag; do measure blocks "$f" "$pop" "$out/$f.$pop"; done
        done
        measure thin kept all lag > "$out/thin.csv"
        analyze_tables bottleneck spectrum
        ;;
    cuts)
        compile_programs skyline composition adaptive planner sections
        for f in A B; do
            for p in kept all lag; do
                measure skyline "$f" "$p" > "$out/$f.$p.skyline.csv"
                measure composition "$f" "$p" > "$out/$f.$p.chain.csv"
                measure adaptive "$f" "$p" > "$out/$f.$p.adaptive.csv"
            done
            measure sections "$f" > "$out/$f.sections.csv"
        done
        analyze_tables skyline
        measure planner > "$out/planner.csv"
        ;;
    neighborhoods)
        compile_programs mobility witness
        for f in A B; do
            for p in all lag; do measure mobility "$f" "$p" "$out/$f.$p"; done
            measure witness "$f" > "$out/$f.witness.csv"
        done
        ;;
    lists)
        compile_programs conditional residue rebuild semantic difference
        measure conditional "$index" "${series[@]}" > "$out/conditional.csv"
        measure residue "$index" "${series[@]}" A B > "$out/residue.csv"
        measure rebuild "$index" full A B "${series[@]}" > "$out/rebuild.csv"
        measure semantic "${series[@]}" > "$out/semantic.csv"
        measure difference 1 A B > "$out/difference.csv"
        ;;
    storage)
        compile_programs packing predictive archive
        measure packing E20 O25 O21 A12 L27 > "$out/packing.csv"
        measure predictive "${series[@]}" > "$out/predictive.csv"
        python3 -B "$src/archive_test.py" "$d/archive"
        measure archive audit "${series[@]}" > "$out/archive.csv"
        ;;
    generic)
        compile_programs generic
        measure generic "${series[@]}" > "$out/generic.csv"
        ;;
    explorer)
        analyze_tables explorer
        ;;
    verify)
        python3 -B "$src/verify.py" "$out" "$ref"
        ;;
    *)
        echo "Unknown stage $stage. Choose from ${all[*]}" >&2
        exit 2
        ;;
    esac
done
echo "[$(date -u +%T)] Complete. Tables in $out" >&2
