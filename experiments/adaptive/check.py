#!/usr/bin/env python3
"""Independent tests of finite answers, physical witnesses and open cycles."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from itertools import product
import json
from math import gcd
from multiprocessing import get_context
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import three_eighths

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "boundary-relations"))
from montage import recover, verify
from physical_oracle import enumerate_boards
from rolling_oracle import shortest

# Each entry specifies rule, k, p, solver width, left edge and first W.
# These examples were located by scanning rules, then enumerating the
# entire physical strip at that W and checking the first active tile.
FIRST = [
    ("B346/S125678", 3, 7, 6, "odd", 63),
    ("B358/S03478", 2, 7, 7, "even", 61),
    ("B357/S017", 1, 7, 7, "even", 76),
    ("B34/S346", 1, 8, 6, "odd", 68),
    ("B37/S014568", 2, 8, 6, "odd", 38),
    ("B3457/S12456", 2, 8, 8, "bg", 36),
]

PADDING = {"odd": 2, "even": 3, "bg": 4}


def examples():
    # The large-period sample has full rows of three or four cells. The
    # general sample varies the residue of the last free row, includes
    # high velocities, and exercises every supported gcd.
    rng = random.Random(1726293)
    for p, k, j in product((7, 8), (1, 2, 3), range(384)):
        edge = ("odd", "bg", "even")[j % 3]
        w = 4 if j % 2 == 0 else 3
        goal = (4 + 15 // w) * p // gcd(p, k)
        low = 3 if j % 5 < 3 else 2
        yield random_rule(rng, low), k, p, PADDING[edge] + w, edge, goal
    rng = random.Random(972153)
    for p in range(2, 9):
        for k, j in product(range(1, p), range(64)):
            edge = ("odd", "bg", "even")[j % 3]
            w = 1 + j % 6
            s = gcd(k, p)
            goal = (4 * p + rng.randint(s, (15 // w) * p)) // s
            low = rng.choice([1, 2, 2, 3, 3])
            yield random_rule(rng, low), k, p, PADDING[edge] + w, edge, goal


def random_rule(rng, low):
    birth = str(low) + "".join(str(n) for n in range(low + 1, 9) if rng.random() < 0.4)
    survival = "".join(str(n) for n in range(9) if rng.random() < 0.46)
    return f"B{birth}/S{survival}"


def decision(binary, work, case, engine, bound, expect, workers, span=None):
    rule, k, p, width, edge, _ = case
    status = work / "status.json"
    output = work / "ship.rle"
    cmd = [binary, "llsss", "--rule", rule, "--left-edge", edge, "--threads", str(workers),
           f"--adaptive-returns={engine}", "--max-memory", "512MiB",
           "--partials", "none", "--partial-output", output, "--status-output", status, f"{k}c{p}-f2b", f"@bg({width})"]
    if bound is not None:
        cmd.extend(["--return-by", str(bound)])
    if span is not None:
        cmd.extend(["--terminal-rows", str(span)])
    result = subprocess.run(cmd, text=True, cwd=work, capture_output=True, timeout=60)
    if result.returncode:
        raise RuntimeError((cmd, result.stdout[-500:], result.stderr[-500:]))
    data = json.loads(status.read_text())
    outcome = data["reason"]
    if expect:
        if (outcome != "completion" or not data["completion"] or data["w_position"] < expect
                or (bound is not None and data["w_position"] > bound)):
            raise AssertionError((case, engine, bound, data))
        params = output.read_text(), rule, k, p, width, edge, False, data["height"]
        if rule == three_eighths.RULE:
            three_eighths.verify(recover(*params))
        else:
            verify(*params)
        # A period request can include a smaller fundamental period.
        # Check both conventions on the two known 2c/8 boards.
        if case in FIRST and gcd(k, p) == 2 and bound == expect:
            phases = recover(*params)
            reduced = phases[p // 2] == {(x, y - k // 2) for x, y in phases[0]}
            if reduced != (rule == "B3457/S12456"):
                raise AssertionError(("unexpected subperiod", case))
    else:
        reasons = {"exhausted"} if bound is None else {"bounded", "exhausted"}
        if (outcome not in reasons or data["exhausted"] != (outcome == "exhausted")
                or data["completion"] or output.read_bytes()):
            raise AssertionError((case, engine, bound, data))
    if data.get("return_engine") != engine or data["checkpoint"] is not None:
        raise AssertionError((case, engine, bound, data))
    if expect and data.get("no_return_through_w_position", 0) >= expect:
        raise AssertionError(("probe falsely ruled out a known witness", case, engine, data))
    return outcome


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--full", action="store_true", help="run 4096 generated boxes and extra positive controls")
    args = parser.parse_args()
    outcomes = Counter()
    with tempfile.TemporaryDirectory() as tmp:
        def check(case, engine, bound, expect, workers, span=None):
            reason = decision(args.binary.resolve(), Path(tmp), case, engine, bound, expect, workers, span)
            outcomes[engine, reason] += 1

        hist = three_eighths.enumerate_strip()
        if hist != {55: 1}:
            raise AssertionError(("isotropic 3c/8", hist))
        print("3c/8", three_eighths.RULE, "first returns", hist, flush=True)
        for engine in ("rows", "slices"):
            for bound in [54, 55, 56, None]:
                check(three_eighths.CASE, engine, bound, 0 if bound == 54 else 55, 3)

        for case in FIRST:
            rule, k, p, width, edge, goal = case
            length = goal * gcd(k, p) - 4 * p
            # Pick the phase with the fewest free cells to enumerate.
            phase = min(range(p), key=lambda t: (length - 1 - k * t) // p + (k * t) // p)
            # The largest bit-parallel oracle allocates more than a GiB.
            # Isolate it so the solver cannot inherit that peak on fork.
            with ProcessPoolExecutor(max_workers=1, mp_context=get_context("spawn")) as oracle:
                bits, hist = oracle.submit(enumerate_boards, rule, k, p, False, width, edge, goal,
                                           maximum=24, phase=phase).result()
            if min(hist, default=0) != goal:
                raise AssertionError((case, hist))
            print(rule, k, p, edge, width, "phase", phase, "bits", bits, "returns", hist, flush=True)
            for engine in ("rows", "slices"):
                for bound, workers in [(goal - 1, 1), (goal, 3), (goal + 1, 1), (None, 3)]:
                    check(case, engine, bound, goal if bound is None or bound >= goal else 0, workers)

        for case in [("B2/S458", 1, 2, 6, "odd", 0), ("B2568/S4567", 1, 3, 6, "odd", 0),
                     ("B24567/S568", 1, 3, 7, "odd", 92), ("B3/S23", 3, 7, 5, "odd", 0),
                     ("B3/S23", 1, 8, 4, "odd", 0)]:
            rule, k, p, width, edge, expected = case
            reason, h, states = shortest(rule, k, p, width, edge, "bg")
            first = h if reason == "completion" else 0
            if first != expected:
                raise AssertionError((case, reason, h))
            print("rolling", rule, k, p, edge, width, states, reason, first, flush=True)
            for workers in (1, 4):
                check(case, "rows", None, first, workers)
                if first:
                    check(case, "rows", first - 1, 0, workers)
                    check(case, "rows", first, first, workers)

        # Embed the 3c/7 example in a wider strip to exercise the
        # projected search and its output conversion. A wider strip may
        # have an earlier return, so 63 is just an upper bound here.
        check(("B346/S125678", 3, 7, 12, "odd", 63), "rows", 63, 1, 1)
        if args.full:
            # Force a four-bit phase at the shared cut. Every previously
            # processed suffix may be shifted left, including to the edge.
            for case in FIRST + [three_eighths.CASE]:
                _, _, p, _, _, goal = case
                check(case, "slices", goal - 1, 0, 1, 4 * p)
                check(case, "slices", goal, goal, 4, 4 * p)
                check(case, "slices", goal + 1, goal, 3, 3 * p + 1)
            for width in [12, 15, 16]:
                check((three_eighths.RULE, 3, 8, width, "odd", 55), "rows", 55, 1, 4)
            # Each of these bounds comes from a known valid pattern.
            # Check exact-bound, padded and unbounded searches. Accept any
            # valid return in the specified range, including earlier ones.
            with Path(__file__).with_name("examples.csv").open() as file:
                for row in csv.DictReader(file):
                    goal = int(row["by"])
                    example = (row["rule"], int(row["k"]), int(row["p"]),
                               int(row["width"]), row["edge"], goal)
                    for bound, workers in [(goal, 1), (goal + 5, 4), (None, 3)]:
                        check(example, "rows", bound, 1, workers)

        boxes = hits = 0
        for i, case in enumerate(examples()):
            if not args.full and i % 97:
                continue
            rule, k, p, width, edge, goal = case
            _, hist = enumerate_boards(rule, k, p, False, width, edge, goal)
            first = min(hist, default=0)
            check(case, "rows", goal, first, 3 if i % 3 == 0 else 1)
            if i % 101 == 0 or first:
                check(case, "slices", goal, first, 3)
            boxes += 1
            hits += bool(first)
            if boxes % 512 == 0:
                print("checked", boxes, "boxes", flush=True)
        print("generated boxes", boxes, "positive", hits)
        for key, count in sorted(outcomes.items()):
            print(*key, count)
        print("all", sum(outcomes.values()), "checks passed")


if __name__ == "__main__":
    main()
