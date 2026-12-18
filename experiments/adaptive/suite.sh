#!/usr/bin/env bash
# Run selected series sequentially. Each point starts a fresh solver.
set -euo pipefail

if (( $# < 2 )); then
    echo "Usage: bash suite.sh BUILD_DIRECTORY SERIES [SERIES ...]" >&2
    exit 2
fi
work=$1
shift
here=$(dirname "$0")
open=o1,o2,o3,o4,o5,o6,o7,o8
bounded=q1,q2,q3,q4,q5,q6,q7,q8,q9,q10,q11,q12,q13,q14

run_series() {
    local name=$1 cases=$2 modes=$3 repeat=$4 timeout=$5 memory=$6
    shift 6
    python3 -B "$here/measure.py" "$work/results/$name" \
        --binary "$work/controls/original/rlife" --reference "$work/base/rlife" --controls "$work/controls" \
        --cases "$cases" --modes "$modes" --repeat "$repeat" --timeout "$timeout" --memory "$memory" \
        --threads "${THREADS:-16}" "$@"
}

for series in "$@"; do
    case "$series" in
        open) run_series "$series" "$open" fixed,auto 3 150 7GiB ;;
        support) run_series "$series" "$open" ring,one_step,rows 3 120 7GiB ;;
        orders) run_series "$series" o7,d19,d31,d2 forward,chronological,adjacent 3 180 7GiB ;;
        chains) run_series "$series" o7,d19 chronological,adjacent,one_lower,rows 3 180 7GiB ;;
        strong) run_series "$series" d19,d17,d3,d12 rows 1 900 7GiB --progress ;;
        closing) run_series "$series" b1,b2,b3,b4,b5,b6,q1,q14 at_zero,always,rows 3 90 7GiB ;;
        filters) run_series "$series" b1,b2,b3,b4,b5,b6,q1,q14 unrestricted,two_rows,at_zero 3 90 7GiB ;;
        near) run_series "$series" b2,b4,b5,q1,q14 far_only,rows 3 90 7GiB ;;
        bounded) run_series "$series" "$bounded" fixed,auto 3 120 7GiB ;;
        contexts) run_series "$series" q1,q2,q5,q7,q8,q12,x5 no_context,layered,slices 3 120 7GiB ;;
        pressure) run_series "$series" o7,d17,r1,r2,r3,r4,o8,r5 regular,slices 3 120 512MiB ;;
        witnesses) run_series "$series" p1,p2,p3,p4,p5,p6,p7,p8 fixed,auto 3 90 7GiB ;;
        stretch) run_series "$series" x1,x2,x3,x4,x5,x6 fixed,auto 1 600 14GiB --progress ;;
        sharing) run_series "$series" x4 layered,slices 1 600 14GiB --progress ;;
        d[0-9]*) run_series "$series" "$series" auto 1 "${TIMEOUT:-43200}" 7GiB --progress ;;
        *) echo "Unknown series $series" >&2; exit 2 ;;
    esac
done
