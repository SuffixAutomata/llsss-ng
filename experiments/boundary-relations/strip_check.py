"""Check adjacent-column filters against independent whole-row search."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess
import sys

from montage import verify
from rolling_oracle import shortest


def run(binary, case, expected, cap, name, krows, passes, offsets, both, triples=0, paths=False, extra=()):
    rule, k, p, width, left = case
    cmd = [binary, rule, f"{k}c{p}-f2b", str(width), left, str(krows), str(passes), str(cap)]
    if offsets:
        cmd.extend(map(str, offsets[1:] or [0]))
    if triples:
        cmd.extend(["--triples", str(triples)])
    if paths:
        cmd.append("--paths")
    if extra:
        cmd.extend(["--also", *map(str, extra)])
    if both:
        cmd.append("--both")
    done = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if done.returncode not in (0, 3):
        raise ValueError((cmd, done.returncode, done.stderr[-500:]))
    trace = list(csv.reader(done.stderr.splitlines()))
    iterations = [row for row in trace if row[0] == "pass"]
    tightened = [row for row in trace if row[0] == "triple"]
    setup = next(row[1] for row in trace if row[0] == "setup")
    layers = next((row[1:] for row in trace if row[0] == "layers"), [""] * 4)
    label, reason, h, prior, stored, attempts, seconds = trace[-1]
    if label != "search" or reason not in ("exhausted", "completion", "capped"):
        raise ValueError((cmd, trace[-1]))
    h, prior, stored = int(h), int(prior), int(stored)
    if (reason == "capped") != (done.returncode == 3):
        raise ValueError((cmd, done.returncode, trace[-1]))
    if expected and reason != "capped":
        outcome, height, states = expected
        if reason != outcome or (outcome == "completion" and h != height) or (not both and prior > states):
            raise ValueError((cmd, expected, trace[-1]))
        if not (passes or offsets or both) and (prior != states or height != h):
            raise ValueError((cmd, "unfiltered BFS differs", expected, trace[-1]))
    if reason != "capped":
        header, *rows = done.stdout.splitlines()
        if header.split() != [reason, str(h)]:
            raise ValueError((cmd, header, trace[-1]))
        if reason == "completion":
            rle = f"x = {len(rows[0])}, y = {len(rows)}, rule = {rule}\n"
            rle += "$".join(rows).replace(".", "b").replace("#", "o") + "!"
            verify(rle, rule, k, p, width, left, False, h)

    return dict(rule=rule, k=k, p=p, width=width, left=left, policy=name, block=krows, limit=passes,
                passes=len(iterations), arcs=iterations[-1][3] if iterations else "",
                triple_passes=len(tightened), after_triples=tightened[-1][3] if tightened else "",
                lookahead="/".join(map(str, offsets)), both=int(both), paths=int(paths),
                second="/".join(map(str, extra)),
                reason=reason, height=h, prior=prior, stored=stored, attempts=attempts,
                front_depth=layers[0], rear_depth=layers[1], front_size=layers[2], rear_size=layers[3],
                setup_s=setup, search_s=seconds)


def controls():
    for name in ("rolling_cases.csv", "rolling_stress.csv"):
        with Path(__file__).with_name(name).open() as f:
            for row in csv.DictReader(f):
                p = int(row["p"])
                if row["right"] != "bg" or p > 5:
                    continue
                case = row["rule"], int(row["k"]), p, int(row["width"]), row["left"]
                expected = row["outcome"], int(row["height"]), int(row["states"])
                if shortest(*case, "bg") != expected:
                    raise ValueError((case, expected))
                yield case, expected


def modes(case, test, life):
    _, k, p, _, _ = case
    if test in ("all", "tables"):
        yield "plain", 1, 0, (), False
        yield "pairs", 1, 12, (), False
        yield "pairs2", 2, 6, (), False
        if p == 3 or life:
            yield "pairs3", 3, 5, (), False
    if test in ("all", "paths"):
        consecutive = (0, 1, 2)
        chain = (p - k, 2 * (p - k)) if p - k > 1 else (p, 2 * p)
        yield "only_partial", 1, 0, (0,), False
        yield "only_three", 1, 0, consecutive, False
        yield "only_chain", 1, 0, (0, *chain), False
        yield "only_dual", 1, 0, consecutive, False, 0, False, chain
        yield "paths", 1, 12, consecutive, False, 0, True
        yield "dual", 1, 12, consecutive, False, 0, False, chain
        yield "path_dual", 1, 12, consecutive, False, 0, True, chain
        yield "both_dual", 1, 12, consecutive, True, 0, True, chain
        if p <= 4:
            yield "triple_dual", 1, 12, consecutive, False, 4, True, chain
    if test in ("all", "plans"):
        # The same precomputed single-equation table in every run.
        # Some schedules coincide when p or the phase offset is small.
        yield "partial", 1, 12, (0,), False
        yield "three", 1, 12, (0, 1, 2), False
        yield "chain", 1, 12, (0, p - k, 2 * (p - k)), False
        yield "center", 1, 12, (0, p - k, p), False
        yield "two_ends", 1, 12, (), True
        yield "two_three", 1, 12, (0, 1, 2), True
    if test in ("all", "triples") and p <= 4:
        yield "triples", 1, 12, (), False, 4
        yield "triple_chain", 1, 12, (0, p - k, 2 * (p - k)), False, 4
        yield "triple_ends", 1, 12, (0, 1, 2), True, 4


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--life", type=int, nargs="+", metavar="WIDTH",
                        help="measure c/4 odd Life instead of the reference suite")
    parser.add_argument("--cap", type=int, default=3000000)
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--test", choices=["tables", "plans", "triples", "paths", "all"], default="all")
    parser.add_argument("--policies", nargs="+", help="select named rows of the comparison")
    parser.add_argument("--unique", action="store_true", help="omit duplicates shared by the two CSV files")
    args = parser.parse_args()
    if args.life:
        cases = [(("B3/S23", 1, 4, width, "odd"), None) for width in args.life]
    else:
        cases = controls()
    writer = None
    tally = Counter()
    seen = set()
    for case, expected in cases:
        if args.unique and case in seen:
            continue
        seen.add(case)
        variants = list(modes(case, args.test, args.life))
        if args.policies:
            variants = [v for v in variants if v[0] in args.policies]
        outcomes = set()
        for r in range(args.repeats):
            for method in variants[::1 if r % 2 == 0 else -1]:
                data = run(args.binary.resolve(), case, expected, args.cap, *method)
                if data["reason"] != "capped":
                    outcomes.add((data["reason"], data["height"] if data["reason"] == "completion" else 0))
                    if len(outcomes) > 1:
                        raise ValueError((case, outcomes))
                data["repeat"] = r + 1
                data["cap"] = args.cap
                if not writer:
                    writer = csv.DictWriter(sys.stdout, fieldnames=list(data), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(data)
                tally[data["reason"]] += 1
                sys.stdout.flush()
    if not writer:
        parser.error("no selected policies apply")
    print(dict(tally), file=sys.stderr)
    if not args.life and tally["capped"]:
        sys.exit(3)


if __name__ == "__main__":
    main()
