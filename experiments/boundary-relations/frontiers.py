"""Compare complete live graphs from one-row and multi-row extensions."""

import argparse
import csv
from pathlib import Path
import sys
import tempfile

from checkpoints import INPUTS, measure, regenerate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("probe", type=Path)
    parser.add_argument("originals", type=Path)
    parser.add_argument("--scratch", type=Path, help="parent for temporary copies")
    parser.add_argument("--block", type=int, choices=(1, 2, 3), default=3)
    parser.add_argument("--cases", nargs="+", choices=INPUTS, default=list(INPUTS))
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "block", "height", "nodes", "leaves", "arcs", "largest_layer",
                     "clause_bytes", "different_clause_bytes"])
    for case in args.cases:
        name = INPUTS[case]
        with tempfile.TemporaryDirectory(dir=args.scratch) as folder:
            path = Path(folder) / name
            regenerate(args.solver, case, path, args.block, log=sys.stderr)
            result, = measure(args.probe, "equal", args.originals / name, path)
            if result[0] != "equal":
                raise ValueError(result)
            writer.writerow([case, args.block, *result[1:]])
            sys.stdout.flush()


if __name__ == "__main__":
    main()
