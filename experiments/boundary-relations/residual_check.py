"""Compare searches over sets of rolling windows with explicit whole-row BFS."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess
import sys

from montage import verify
from rolling_oracle import shortest
from strip_check import run as explicit


def check(binary, problem, expected, cap, mode, target, look, passes, flip, prior):
    rule, k, p, width, left = problem
    cmd = [binary, rule, f"{k}c{p}-f2b", str(width), left, str(cap), str(target)]
    if mode != "sets":
        cmd.append("--" + mode)
    if look:
        cmd.extend(["--look", *map(str, look)])
    if passes:
        cmd.extend(["--passes", str(passes)])
    if flip:
        cmd.append("--flip")
    done = subprocess.run(cmd, text=True, capture_output=True, timeout=240)
    if done.returncode not in (0, 3):
        raise ValueError((cmd, done.returncode, done.stderr[-400:]))
    trace, = csv.reader(done.stderr.splitlines())
    reason, h = trace[:2]
    if (reason == "capped") != (done.returncode == 3):
        raise ValueError((cmd, trace))
    if reason != "capped":
        if reason not in ("completion", "exhausted", "bounded"):
            raise ValueError((cmd, trace))
        header, *rows = done.stdout.splitlines()
        if header.split() != [reason, h]:
            raise ValueError((cmd, header, trace))
        if expected:
            outcome, depth, _ = expected
            hit = outcome == "completion" and (not target or depth <= target)
            if (hit and (reason != "completion" or int(h) != depth)) or (not hit and reason == "completion"):
                raise ValueError((cmd, expected, trace))
            if reason == "exhausted" and outcome == "completion":
                raise ValueError(("false exhaustion", cmd, expected, trace))
        if reason == "bounded" and int(h) != target:
            raise ValueError((cmd, trace))
        if reason == "completion":
            rle = f"x = {len(rows[0])}, y = {len(rows)}, rule = {rule}\n"
            rle += "$".join(rows).replace(".", "b").replace("#", "o") + "!"
            verify(rle, rule, k, p, width, left, False, int(h))
        if mode == "subtract" and prior and int(trace[11]) != prior:
            raise ValueError(("rolling set cardinality", cmd, trace, prior))
    return [*problem, mode, target, cap, expected[2] if expected else "", *trace,
            "/".join(map(str, look)), passes, int(flip), prior or ""]


def examples():
    seen = set()
    for name in ("rolling_cases.csv", "rolling_stress.csv"):
        with Path(__file__).with_name(name).open() as f:
            for row in csv.DictReader(f):
                if row["right"] != "bg":
                    continue
                problem = row["rule"], int(row["k"]), int(row["p"]), int(row["width"]), row["left"]
                if problem in seen:
                    continue
                seen.add(problem)
                expected = shortest(*problem, "bg")
                if expected != (row["outcome"], int(row["height"]), int(row["states"])):
                    raise ValueError((problem, expected))
                yield problem, expected
    problem = "B35678/S0238", 1, 2, 6, "odd"
    if problem not in seen:
        yield problem, shortest(*problem, "bg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--cap", type=int, default=1800000)
    parser.add_argument("--life", type=int, nargs="+")
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--near", action="store_true")
    parser.add_argument("--reference", type=Path, help="compare cardinalities with rolling_strips")
    parser.add_argument("--modes", nargs="+", choices=["sets", "deterministic", "subtract"],
                        default=["sets", "deterministic", "subtract"])
    parser.add_argument("--plans", nargs="+", choices=["one", "three", "chain", "tables"],
                        default=["one", "three", "chain", "tables"])
    parser.add_argument("--directions", nargs="+", choices=["left", "right"], default=["left", "right"])
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["rule", "k", "p", "width", "left", "mode", "target", "cap", "oracle_prior",
                     "outcome", "height", "finished", "queued", "largest_layer", "nodes", "arcs",
                     "images", "memo_hits", "repeated", "prior", "prior_paths", "paths", "products",
                     "look", "passes", "flipped", "matching_bfs_prior"])
    tally = Counter()
    cases = examples() if not args.life else [(("B3/S23", 1, 4, w, "odd"), None) for w in args.life]
    for problem, expected in cases:
        targets = [args.limit]
        if args.near and expected and expected[0] == "completion":
            targets += [expected[1] - 1, expected[1]]
        for target in targets:
            outcomes = set()
            seen = set()
            for policy in args.plans:
                _, k, p, _, _ = problem
                look = {"one": (), "three": (1, 2), "chain": (p - k, 2 * (p - k)), "tables": (1, 2)}[policy]
                passes = 12 if policy == "tables" else 0
                if (look, passes) in seen or (passes and p > 5):
                    continue
                seen.add((look, passes))
                prior = 0
                if args.reference and target == 0 and p <= 5:
                    test = explicit(args.reference.resolve(), problem, expected, args.cap, policy,
                                    1, passes, (0, *look), False)
                    if test["reason"] != "capped":
                        prior = test["prior"]
                        outcomes.add(str(test["height"]) if test["reason"] == "completion" else "no")
                for direction in args.directions:
                    flip = direction == "right"
                    for mode in args.modes:
                        record = check(args.binary.resolve(), problem, expected, args.cap, mode,
                                       target, look, passes, flip, prior)
                        tally[record[9]] += 1
                        if record[9] != "capped":
                            outcomes.add(record[10] if record[9] == "completion" else "no")
                            if len(outcomes) > 1:
                                raise ValueError((problem, outcomes))
                        writer.writerow(record)
                        sys.stdout.flush()
    print(dict(tally), file=sys.stderr)


if __name__ == "__main__":
    main()
