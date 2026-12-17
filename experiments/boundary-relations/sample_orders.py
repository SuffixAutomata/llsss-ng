"""Measure adaptive row schedules and compare with chronological order."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys

from order_profile import CASES, SAMPLES


# Score an arc, a walk of three or six arcs, or an arc plus a second
# assignment with varying weights on the first one.
POLICIES = [(1, 0), (3, 0), (6, 0), (1, 1), (1, 4), (1, 8)]


def measurements(binary, indices, count):
    with Path(__file__).with_name("order_costs.csv").open() as file:
        reference = [row for row in csv.DictReader(file) if row["objective"] == "chronological"]
    for i in indices:
        case, _, width, first, length = SAMPLES[i]
        _, _, rule, geometry, left = CASES[case]
        ref = reference[i]
        for span, weight in POLICIES:
            cmd = [binary, rule, geometry, str(width), left, str(first + length), str(first),
                   str(count), str(span), str(weight)]
            run = subprocess.run(cmd, text=True, capture_output=True, timeout=180)
            data = [case, width, first, length, count, span, weight]
            if run.returncode == 3:
                yield [*data, "cap", *([""] * 6)]
                continue
            if run.returncode:
                raise RuntimeError((cmd, run.stderr[-400:]))
            order, arcs, positions, vertices, edges, _, _ = run.stdout.strip().split(",")
            if vertices != ref["final_vertices"] or edges != ref["final_arcs"]:
                raise ValueError((i, run.stdout, ref))
            yield [*data, order, arcs, positions, vertices, edges,
                   round(int(arcs) / int(ref["input_arcs"]), 5),
                   round(int(positions) / int(ref["position_arcs"]), 5)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--index", type=int, nargs="+", choices=range(len(SAMPLES)), default=range(len(SAMPLES)))
    parser.add_argument("--samples", type=int, default=1024)
    args = parser.parse_args()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["case", "width", "first", "length", "samples", "span", "weight", "order",
                  "input_arcs", "position_arcs", "final_vertices", "final_arcs", "ratio", "position_ratio"])
    for row in measurements(args.binary.resolve(), args.index, args.samples):
        out.writerow(row)
        sys.stdout.flush()


if __name__ == "__main__":
    main()
