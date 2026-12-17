"""Independent tiny orthogonal rolling-graph and physical completion checks."""

import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import product
import json
from math import gcd
from pathlib import Path
import re
import subprocess
import tempfile


def rule_sets(rule):
    birth, survival = rule.upper().split("/")
    if not birth.startswith("B") or not survival.startswith("S") or "0" in birth:
        raise ValueError("requires totalistic rules with a stable background")
    return set(map(int, birth[1:])), set(map(int, survival[1:]))


def shortest(rule, k, p, width, left, right):
    """Breadth-first search over ordered tuples of 2p whole rows, oldest first."""
    if gcd(k, p) != 1 or not 0 < k < p:
        raise ValueError("requires a coprime orthogonal velocity")
    allowed = rule_sets(rule)

    def legal(row, edge, outer, inner):
        if edge == "bg":
            return row & (outer | inner) == 0
        if edge == "odd":
            return True
        if edge == "even":
            return bool(row & outer) == bool(row & inner)
        raise ValueError(edge)

    rows = [v for v in range(1 << width) if legal(v, left, 1, 2) and
            legal(v, right, 1 << (width - 1), 1 << (width - 2))]

    def extend(y):
        a = 0 if left == "bg" else (y >> (1 if left == "odd" else 2)) & 1
        b = 0 if right == "bg" else (y >> (width - (2 if right == "odd" else 3))) & 1
        return (y << 1) | a | (b << (width + 1))

    totals = {y: [((extend(y) >> i) & 7).bit_count() for i in range(width)] for y in rows}

    @lru_cache(None)
    def reverse(top, middle):
        out = defaultdict(list)
        for bottom in rows:
            evolved = 0
            for x, (a, b, c) in enumerate(zip(totals[top], totals[middle], totals[bottom])):
                state = (middle >> x) & 1
                evolved |= int(a + b + c - state in allowed[state]) << x
            out[evolved].append(bottom)
        return out

    zero = (0,) * (2 * p)
    seen = {zero}
    layer = {zero}
    h = len(zero)
    while layer:
        h += 1
        next_layer = set()
        for q in layer:
            # F(r[-2p], r[-p], X) = r[k-p]. No partial geometry
            # projections, support sweeps, BCAF tags or trie paths.
            for bottom in reverse(q[0], q[p]).get(q[p + k], ()):
                if q == zero and not bottom:
                    continue
                nxt = q[1:] + (bottom,)
                if nxt == zero:
                    return "completion", h, len(seen)
                if nxt not in seen:
                    next_layer.add(nxt)
        seen.update(next_layer)
        layer = next_layer
    return "exhausted", h, len(seen)


def decode(text):
    header = re.search(r"x = (\d+), y = (\d+), rule = (\S+)\n", text)
    width, height = int(header[1]), int(header[2])
    live = set()
    x = y = 0
    for n, symbol in re.findall(r"(\d*)([ob$!])", "".join(text[header.end():].splitlines())):
        if symbol == "!":
            break
        count = int(n or 1)
        if symbol == "$":
            x = 0
            y += count
            continue
        if symbol == "o":
            live.update((x + i, y) for i in range(count))
        x += count
        if x > width or y >= height:
            raise ValueError("RLE outside header dimensions")
    else:
        raise ValueError("missing RLE terminator")
    return live, width, header[3]


def check_evolution(text, rule, k, p, width, left, right):
    """Evolve the first displayed physical phase directly for p generations."""
    live, image_width, actual_rule = decode(text)
    if actual_rule != rule or not live or (image_width + 16) % p != 0:
        raise ValueError("invalid completion montage")
    allowed = rule_sets(rule)
    stride = (image_width + 16) // p
    phases = [{(x % stride, y) for x, y in live if x // stride == t} for t in range(p)]
    if any(x >= stride - 16 for phase in phases for x, y in phase):
        raise ValueError("live cell in separator")
    # Two mirrors define a laterally periodic strip. The displayed reflected
    # copies overlap, so simulate one period on a cylinder in those cases.
    span = None
    if left != "bg" and right != "bg":
        span = 2 * (width - 1) - (left == "even") - (right == "even")
        for i, part in enumerate(phases):
            tile = {(x % span, y) for x, y in part}
            copies = {(x + d, y) for x, y in tile for d in range(0, stride - 16, span) if x + d < stride - 16}
            if copies != part:
                raise ValueError("inconsistent reflected copies")
            phases[i] = tile

    def step(cells):
        counts = Counter(((x + dx) % span if span else x + dx, y + dy)
                         for x, y in cells for dx, dy in product(range(-1, 2), repeat=2) if dx or dy)
        return {z for z in cells | counts.keys() if counts[z] in allowed[z in cells]}

    def normalize(cells):
        x0 = 0 if span else min(x for x, y in cells)
        y0 = min(y for x, y in cells)
        return {(x - x0, y - y0) for x, y in cells}

    current = phases[0]
    for i, phase in enumerate(phases):
        if normalize(current) != normalize(phase):
            raise ValueError(f"mismatching physical phase {i}")
        current = step(current)
    if current != {(x, y - k) for x, y in phases[0]}:
        raise ValueError("wrong translation after one period")
    return [len(part) for part in phases]


def check_solver(binary, case, answer, variant, workers, work, halt):
    rule, k, p, width, left, right = case
    rows, gap, strip = variant
    args = [binary, "llsss", "--filters", "bcaf", "--rule", rule, "--left-edge", left,
            "--right-edge", right, "--threads", str(workers), "--phase-timings", "--rolling-cover", "1",
            "--boundary-rows", str(rows), "--save", "none", "--partials", "none", "--halts", f"w_pos:{halt}",
            "--status-output", work / "status.json", "--partial-output", work / "completion.rle"]
    if strip:
        args += ["--return-strip", str(strip)]
    if gap:
        args += ["--boundary-gap", str(gap)]
    result = subprocess.run([*args, f"{k}c{p}-f2b", f"@bg({width})"], text=True, capture_output=True, timeout=30)
    if result.returncode:
        raise RuntimeError((case, variant, result.stderr[-500:]))
    status = json.loads((work / "status.json").read_text())
    if status["reason"] != answer[0] or (answer[0] == "completion" and status["height"] != answer[1]):
        raise ValueError((case, variant, answer, status))
    if answer[0] == "completion":
        check_evolution((work / "completion.rle").read_text(), *case)
    return sum(int(n) for n in re.findall(r" dropped (\d+)", result.stderr))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 3])
    parser.add_argument("--quick", action="store_true", help="test just the three-row variant with gap three")
    parser.add_argument("--strips", action="store_true", help="compare reverse strip tables with and without lookahead")
    parser.add_argument("--stress", action="store_true", help="run the larger rolling graphs")
    args = parser.parse_args()
    variants = [(3, 3)] if args.quick else [(1, 0), (2, 0), (3, 0), (2, 2), (3, 3), (3, 4)]
    counts = Counter()
    reused = trials = 0
    name = "rolling_stress.csv" if args.stress else "rolling_cases.csv"
    with tempfile.TemporaryDirectory() as temp, Path(__file__).with_name(name).open() as file:
        for row in csv.DictReader(file):
            case = (row["rule"], int(row["k"]), int(row["p"]), int(row["width"]), row["left"], row["right"])
            answer = shortest(*case)
            if answer != (row["outcome"], int(row["height"]), int(row["states"])):
                raise ValueError((case, answer, row))
            counts[answer[0]] += 1
            if args.strips:
                settings = [(3, gap, m) for gap in (0, 3) for m in (2, 3) if 2 * m * case[2] <= 28]
            else:
                settings = [(rows, gap, 0) for rows, gap in variants]
            for workers, variant in product(args.threads, settings):
                reused += check_solver(args.binary.resolve(), case, answer, variant, workers, Path(temp),
                                       260 if args.stress else 125)
                trials += 1
    print(f"{counts['completion']} shortest returns, {counts['exhausted']} exhausted graphs")
    print(f"{trials} solver checks passed, {reused} dropped vertices across the runs")


if __name__ == "__main__":
    main()
