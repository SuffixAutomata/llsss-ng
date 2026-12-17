"""Pick row orders by subset DP on a small instance, then measure transfer."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys

from benchmark import CASES

# Case, training width, test width, first free row (zero-based), block size.
# All rules here are coprime orthogonal, with fixed zero on the right.
SAMPLES = [
    ("4", 8, 15, 16, 8),
    ("5", 9, 15, 17, 8),
    ("3", 9, 15, 17, 8),
    ("1", 10, 20, 18, 8),
    ("8", 7, 10, 17, 8),
    ("7", 8, 10, 22, 6),
    ("8", 6, 7, 31, 6),
    ("1", 10, 16, 26, 5),
    ("5", 8, 12, 24, 5),
    ("3", 9, 12, 25, 5),
    ("4", 9, 15, 22, 5),
    ("10", 7, 8, 31, 6),
]


def graph(binary, spec, width, extra):
    case, _, _, first, length = spec
    _, _, rule, geometry, left = CASES[case]
    cmd = [binary, rule, geometry, str(width), left, str(first + length), *map(str, extra)]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if result.returncode:
        raise RuntimeError((cmd, result.stderr[-400:]))
    return result


def profile(binary, spec, cap):
    _, small, _, first, length = spec
    run = graph(binary, spec, small, [cap, "--profile", first])
    states = {}
    for row in csv.reader(run.stdout.splitlines()):
        if row[0] == "subset":
            states[int(row[1])] = tuple(map(int, row[2:]))
    if (1 << length) - 1 not in states:
        raise ValueError(("training graph did not reach the bound", spec, run.stdout[-300:]))
    return states


def order(states, length, objective):
    """Minimize the total input arcs across all measured intermediate graphs."""
    best = {0: (0, ())}
    for mask in sorted(states):
        if not mask:
            continue
        choices = []
        for j in range(length):
            prev = mask ^ (1 << j)
            if prev < mask and prev in best:
                cost, path = best[prev]
                choices.append((cost + states[prev][objective], path + (j,)))
        if choices:
            best[mask] = min(choices)
    return best[(1 << length) - 1]


def measure(binary, spec, width, permutation):
    _, _, _, first, length = spec
    result = graph(binary, spec, width, ["--positions", "--order", first, permutation])
    if result.stdout.split() != ["halt", str(first + length)]:
        raise ValueError(("incomplete test workload", spec, result.stdout[:120]))
    rows = {int(r[1]): tuple(map(int, r[2:4] + r[5:7])) for r in csv.reader(result.stderr.splitlines())
            if r[0] == "graph" and int(r[1]) >= first}
    if len(rows) != length + 1:
        raise ValueError("missing measurement")
    return tuple(rows[h] for h in range(first, first + length + 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graph", type=Path)
    parser.add_argument("--cap", type=int, default=4000000, help="max arcs per training graph")
    parser.add_argument("--samples", type=int, nargs="+", default=range(len(SAMPLES)), help="zero-based sample indices")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "train_width", "width", "first", "length", "subsets", "of", "objective",
                     "order", "train_input_arcs", "train_position_arcs", "input_arcs", "position_arcs",
                     "final_vertices", "final_arcs"])
    for index in args.samples:
        spec = SAMPLES[index]
        _, _, width, first, length = spec
        states = profile(args.graph, spec, args.cap)
        reference = None
        for label, column in [("chronological", None), ("unique", 1), ("positions", 3)]:
            steps = range(length) if column is None else order(states, length, column)[1]
            path = "".join("0123456789abcdef"[j] for j in steps)
            test = measure(args.graph, spec, width, path)
            if reference is None:
                reference = test[-1]
            if test[-1] != reference:
                raise ValueError(("different aligned graphs", spec, path, reference, test[-1]))
            train = []
            subset = 0
            for j in steps:
                train.append(states[subset])
                subset |= 1 << j
            writer.writerow([*spec, len(states), 1 << length, label, path,
                             *(sum(r[c] for r in data) for data in (train, test[:-1]) for c in (1, 3)),
                             *reference[:2]])
            sys.stdout.flush()


if __name__ == "__main__":
    main()

