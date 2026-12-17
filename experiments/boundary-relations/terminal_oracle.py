"""Check bounded search against whole-row BFS and the physical CA."""

import argparse
from collections import Counter
import csv
from itertools import product
import json
from math import gcd
from pathlib import Path
import re
import subprocess
import tempfile

from montage import verify
from rolling_oracle import check_evolution, shortest


# Additional finite ships. Check the ordinary solver too in these geometries
# since the small whole-row reference assumes coprime orthogonal motion.
# Each goal is in W tiles, including the background windows.
TILES = [
    ("B3/S23", 1, 4, True, 6, "bg", 24),
    ("B36/S23", 1, 4, True, 6, "bg", 24),
    ("B3/S23", 1, 4, True, 5, "gse", 24),
    ("B36/S23", 1, 4, True, 5, "gse", 24),
    ("B36/S0238", 1, 4, True, 5, "gse", 24),
    ("B36/S03458", 2, 4, False, 6, "gso", 15),
    ("B3568/S01478", 2, 4, False, 6, "gso", 14),
    ("B3478/S13457", 2, 6, False, 5, "gse", 22),
    ("B356/S01247", 2, 6, False, 5, "gso", 23),
    ("B35/S1268", 2, 6, False, 5, "gse", 21),
    ("B35678/S12568", 2, 6, False, 5, "gse", 21),
    ("B34/S0345", 2, 6, False, 5, "gse", 22),
    ("B348/S345", 1, 3, False, 6, "even", 22),
    ("B356/S014567", 1, 2, False, 6, "odd", 14),
]


def run(binary, work, case, diagonal, goal, expected, workers=1, variant=None, probe=None, strip=None):
    rule, k, p, width, left, right = case
    tile = (2 if diagonal else 1) * gcd(k, p)
    status = work / "status.json"
    output = work / "ship.rle"
    cmd = [binary, "llsss", "--threads", str(workers), "--phase-timings", "--rule", rule,
           "--left-edge", left, "--right-edge", right, "--max-memory", "512MiB",
           "--partial-output", output, "--status-output", status,
           f"{k}c{p}{'d' if diagonal else ''}-f2b", f"@bg({width})"]
    if variant is None:
        cmd += ["--halts", f"w_pos:{goal}", "--filters", "bcaf", "--save", "none", "--partials", "none"]
    else:
        rows, gap, cover, free = variant
        cmd += ["--boundary-rows", str(rows)]
        if goal is not None:
            cmd += ["--return-by", str(goal)]
        if probe:
            cmd += ["--probe-returns", str(probe)]
        if strip:
            cmd += ["--return-strip", str(strip)]
        if free is not None:
            cmd += ["--terminal-rows", str(free)]
        if gap:
            cmd += ["--boundary-gap", str(gap)]
        if cover:
            cmd += ["--rolling-cover", str(cover)]
    response = subprocess.run(cmd, text=True, capture_output=True, timeout=40)
    if response.returncode:
        raise RuntimeError((cmd, response.stderr[-500:]))
    data = json.loads(status.read_text())
    reason = data["reason"]
    if reason not in {"exhausted", "completion", "halt" if variant is None else "bounded"}:
        raise ValueError(("incomplete", cmd, data))
    if (reason == "completion") != bool(expected):
        raise ValueError(("wrong existence result", cmd, expected, data))
    if variant is not None and (data.get("return_by_w_position") != goal or data.get("probe_interval") != probe
                                or data["checkpoint"] is not None or (goal is None and reason == "bounded")):
        raise ValueError(("inconsistent status", cmd, data))
    if expected:
        if data["height"] < expected * tile or (goal is not None and data["height"] > goal * tile) or data["height"] % tile:
            raise ValueError(("height", cmd, data))
        if right == "bg":
            verify(output.read_text(), rule, k, p, width, left, diagonal, data["height"])
        else:
            check_evolution(output.read_text(), *case)
    elif output.read_bytes():
        raise ValueError(("spurious output", cmd, data))
    mode = re.search(r"^Terminal cut .* mode (\w+)", response.stderr, re.M)
    counts = Counter({reason: 1, mode[1] if mode else "no join": 1})
    if "exceeded limits" in response.stderr:
        counts["retried"] += 1
    return counts


def check_orthogonal(args, work):
    counts = Counter()
    variants = [(1, 1, 0), (3, 2, 0), (1, 3, 0), (3, 3, 3), (3, 3, 0)]
    with Path(__file__).with_name("rolling_cases.csv").open() as file:
        for row in csv.DictReader(file):
            case = (row["rule"], int(row["k"]), int(row["p"]), int(row["width"]), row["left"], row["right"])
            reason, h, size = shortest(*case)
            if (reason, h, size) != (row["outcome"], int(row["height"]), int(row["states"])):
                raise ValueError((case, row, reason, h, size))
            p = case[2]
            if reason == "completion":
                bounds = [(h - 1, None), (h, h), (h + 2, h)]
            else:
                bounds = [(min(4 * p + 7, h), None)]
            # Use the maximum depth with cover, and vary the cut on
            # background-right cases. The shorter cap may equal 3p.
            caps = [(3 * p, True)]
            if not args.quick and case[-1] == "bg":
                caps += [(min(n, 3 * p), False) for n in (0, 2, 5, 8, 10)]
            for (goal, expected), (free, cover), (workers, rows, gap) in product(
                    bounds, caps, variants[-1:] if args.quick else variants):
                counts += run(args.binary, work, case, False, goal, expected, workers,
                              (rows, gap, int(cover or rows == 2), free))
    return counts


def check_tiles(args, work):
    counts = Counter()
    for rule, k, p, diag, width, left, goal in TILES:
        case = (rule, k, p, width, left, "bg")
        run(args.reference or args.binary, work, case, diag, goal, goal)
        for bound in (goal - 1, goal, goal + 1):
            for i, cap in enumerate([None] if args.quick else [None, 0, 1, p + 1, 3 * p]):
                counts += run(args.binary, work, case, diag, bound, goal if bound >= goal else None,
                              3 if i % 2 else 1, (3, 3 if i in (1, 3) else 0, i % 2, cap))
    return counts


def check_probes(args, work):
    counts = Counter()
    with Path(__file__).with_name("rolling_cases.csv").open() as file:
        for row in csv.DictReader(file):
            if row["right"] != "bg":
                continue
            case = (row["rule"], int(row["k"]), int(row["p"]), int(row["width"]), row["left"], row["right"])
            reason, height, _ = shortest(*case)
            first = height if reason == "completion" else None
            p = case[2]
            strip = 3 if p <= 4 else 2
            for interval, goal, answer in [(2, height - 1, None), (p, height, first), (2 * p, None, first)]:
                counts += run(args.binary, work, case, False, goal, answer, 3, (3, 3, 1, None), interval, strip)
    for rule, k, p, diag, width, left, goal in TILES:
        case = (rule, k, p, width, left, "bg")
        for interval, limit, answer in [(1, goal - 1, None), (2, goal, goal), (3, None, goal)]:
            counts += run(args.binary, work, case, diag, limit, answer, 3, (3, 0, 1, p + 1), interval)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--reference", type=Path, help="optional original solver for multi-subtile checks")
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--probes", action="store_true", help="exercise open searches and earlier probes before the bound")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        if args.probes:
            print("Probe checks", dict(check_probes(args, Path(temp))), flush=True)
            return
        print("Whole-row oracle", dict(check_orthogonal(args, Path(temp))), flush=True)
        print("Additional physical checks", dict(check_tiles(args, Path(temp))), flush=True)


if __name__ == "__main__":
    main()
