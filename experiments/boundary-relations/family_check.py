"""Compare physical enumeration and two search plans on whole families of rules."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import sys
import tempfile

from physical_oracle import enumerate_boards
from terminal_oracle import run


# Vary two extra birth counts and every survival count in each geometry.
# Include the birth sets of the two physical examples with first returns
# at 14 and 22 in physical_boards.csv. Use a slightly larger horizon.
FAMILIES = [(2, "odd", 16, ("3", "35", "36", "356")),
            (3, "even", 24, ("3", "34", "38", "348"))]


def check(args):
    binary, p, edge, bound, birth, survival = args
    rule = f"B{birth}/S{survival}"
    problem = rule, 1, p, False, 6, edge, bound
    bits, hist = enumerate_boards(*problem)
    for t in range(1, p):
        n, check_hist = enumerate_boards(*problem, phase=t)
        if (n, check_hist) != (bits, hist):
            raise ValueError(("different phase", problem, t, hist, check_hist))
    first = min(hist, default=0)
    case = rule, 1, p, 6, edge, "bg"
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        answers = []
        for variant, interval in [((3, 0, 0, 3 * p), None), ((3, 3, 1, p + 1), 2)]:
            run(binary, work, case, False, bound, first, 1, variant, probe=interval)
            status = json.loads((work / "status.json").read_text())
            if first and status["height"] not in hist:
                raise ValueError(("unsupported return", problem, hist, status))
            answers.append(status["height"] if first else status["reason"])
        if first:
            run(binary, work, case, False, first - 1, None, 1, (2, 0, 0, 0))
            run(binary, work, case, False, first, first, 1, (2, 0, 0, 0))
    histogram = "/".join(f"{w}={hist[w]}" for w in sorted(hist))
    return rule, p, edge, bound, bits, histogram, first, *answers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("-j", "--jobs", type=int, default=4)
    args = parser.parse_args()
    binary = args.solver.resolve()
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(("rule", "p", "left", "bound", "initial_bits", "histogram", "first", "join", "probes"))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for p, edge, bound, births in FAMILIES:
            for birth in births:
                inputs = [(binary, p, edge, bound, birth, "".join(str(k) for k in range(9) if mask & (1 << k)))
                          for mask in range(512)]
                outcomes = Counter()
                for data in pool.map(check, inputs):
                    output.writerow(data)
                    outcomes[data[6]] += 1
                sys.stdout.flush()
                print(p, edge, f"B{birth}", dict(outcomes), file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
