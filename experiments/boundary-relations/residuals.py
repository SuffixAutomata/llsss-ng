"""Measure safe one-sided reductions of the labelled rolling graph."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys

from benchmark import INPUTS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("originals", type=Path)
    parser.add_argument("--cases", nargs="+", choices=INPUTS, default=list(INPUTS))
    parser.add_argument("--sides", nargs="+", choices=["left", "right"], default=["right", "left"])
    parser.add_argument("--plans", action="store_true", help="also compare predicted sweep costs for K=1,2,3")
    args = parser.parse_args()
    out = csv.writer(sys.stdout, lineterminator="\n")
    extra = [f"{field}_{i}" for i in range(1, 4) for field in ("bits", "groups", "visits")] if args.plans else []
    out.writerow(["case", "towards", "position", "vertices", "arcs", "classes",
                  "reduced_arcs", "distinct_lists", "list_entries", *extra])
    for case in args.cases:
        path = args.originals / INPUTS[case]
        totals = set()
        for side in args.sides:
            mode = f"--plan-{side}" if args.plans else f"--{side}"
            run = subprocess.run([args.probe, mode, path], text=True, stdout=subprocess.PIPE, check=True)
            vertices = arcs = 0
            for row in csv.reader(run.stdout.splitlines()):
                if len(row) == 1 and row[0].startswith("checkpoint loaded"):
                    continue
                if row[0] != side or len(row) != 8 + len(extra):
                    raise ValueError(row)
                _, n, m, classes, reduced, lists, entries = map(int, row[1:8])
                if args.plans:
                    for j in (8, 11, 14):
                        bits, groups, visits = map(int, row[j:j + 3])
                        if not (lists <= groups <= classes and entries <= visits <= reduced):
                            raise ValueError(("inconsistent argument counts", row))
                if not (0 < lists <= classes <= n and 0 <= entries <= reduced <= m):
                    raise ValueError(row)
                vertices += n
                arcs += m
                out.writerow([case, *row])
            if not vertices:
                raise ValueError(("no graph", case, side))
            totals.add((vertices, arcs))
            sys.stdout.flush()
            print(f"{path.name} {side} OK", file=sys.stderr, flush=True)
        if len(totals) != 1:
            raise ValueError(("inconsistent graph sizes", case, totals))


if __name__ == "__main__":
    main()
