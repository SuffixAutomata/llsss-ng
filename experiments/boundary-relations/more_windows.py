"""Measure whole-window intersections at additional, unpartitioned cuts."""

import argparse
import csv
from pathlib import Path
import resource
import subprocess
import sys
import tempfile

from benchmark import CASES


def output(command, timeout):
    run = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
    if run.returncode:
        raise ValueError((command, run.returncode, run.stderr[-600:]))
    return list(csv.reader(run.stdout.splitlines()))


def analyze(args, case, folder):
    key, goal = case.split(":")
    width, _, rule, geom, edge = CASES[key]
    if "d-" in geom:
        raise ValueError("the additional cuts use one row per W tile")
    name = f"test{key}"
    path = folder / f"{name}_{goal}"
    output([args.solver, "llsss", "--rule", rule, "--left-edge", edge, "--filters", "bcaf",
            "--threads", "16", "--boundary-rows", "3", "--halts", f"w_pos:{goal}",
            "--partials", "none", "--save", "final", "--savedir", folder,
            "--search-name", name, geom, f"@bg({width})"], args.timeout)
    if not path.is_file():
        raise ValueError(f"solver did not reach {goal}")
    labels, = [r for r in output([args.probe, "--labels", path], args.timeout) if r and r[0] == "labels"]
    products = [row for row in output([args.probe, "--product", path], args.timeout) if row and row[0] == "product"]
    if not products or products[0][1:3] != [goal, goal]:
        raise ValueError((case, labels, products[:1]))
    for row in products:
        yield [key, *labels[1:], *row[2:]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("probe", type=Path)
    parser.add_argument("cases", nargs="+", metavar="CASE:HEIGHT")
    parser.add_argument("--timeout", type=int, default=300)
    parser.add_argument("--limit-gib", type=int, default=18)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    if args.limit_gib:
        _, hard = resource.getrlimit(resource.RLIMIT_AS)
        resource.setrlimit(resource.RLIMIT_AS, (args.limit_gib * 2**30, hard))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "height", "leaves", "labels", "tagged", "max_group",
                     "other_height", "endpoints", "both_witnessed"])
    for case in args.cases:
        with tempfile.TemporaryDirectory() as temp:
            writer.writerows(analyze(args, case, Path(temp)))
            sys.stdout.flush()
            print(case, "OK", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
