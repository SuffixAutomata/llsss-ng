"""Exhaust finite time-zero boards in physical x,y,t, including diagonal glides.

Each bit of a Python integer is a complete initial board. There is no slice
graph, temporal inversion, or quotient-lattice code in the enumeration.
"""

import argparse
from collections import Counter, defaultdict
import csv
from itertools import product
from math import gcd
from pathlib import Path
import sys
import tempfile

from rolling_oracle import rule_sets
from terminal_oracle import run, TILES


def variables(n):
    # Board i in 0..2^n-1 sets variable j to the j-th bit of i.
    for j in range(n):
        length = 1 << j
        word = ((1 << length) - 1) << length
        for k in range(j + 1, n):
            word |= word << (1 << k)
        yield word


def evolve(cells, rule, universe):
    # Add the eight live bits independently at each board index. The
    # external halo is necessary to catch births outside the search strip.
    counts = defaultdict(lambda: [0, 0, 0, 0])
    for (x, y), mask in cells.items():
        if mask:
            for dx, dy in product(range(-1, 2), repeat=2):
                bits = counts[x + dx, y + dy]
                if dx or dy:
                    carry = mask
                    for j in range(4):
                        bits[j], carry = bits[j] ^ carry, bits[j] & carry
                        if not carry:
                            break
    out = {}
    birth, survive = rule
    for xy, bits in counts.items():
        current = cells.get(xy, 0)
        live = 0
        for n in birth | survive:
            same = universe
            for j, mask in enumerate(bits):
                same &= mask if n & (1 << j) else ~mask
            if n not in birth:
                same &= current
            elif n not in survive:
                same &= ~current
            live |= same
        if live:
            out[xy] = live
    return out


def agree(good, cells, target):
    for xy in cells.keys() | target.keys():
        good &= ~(cells.get(xy, 0) ^ target.get(xy, 0))
    return good


def enumerate_boards(rule, k, p, diagonal, width, edge, goal, maximum=21, phase=0):
    """Return number of initial bits, then a histogram by earliest end tile."""
    # r increases along the ship. u is the transverse coordinate.
    scale = 2 if diagonal else 1
    tile = scale * gcd(k, p)
    blank = 2 * scale * p
    space = tile * goal - blank
    reflected = ({"odd": 2, "gse": 3, "gso": 2} if diagonal else
                 {"odd": 0, "even": 1, "gse": 1, "gso": 0})
    axis = reflected.get(edge)
    upper = scale * (width - 2) - 1
    lower = 2 * scale if edge == "bg" else axis - upper
    glide = edge in ("gso", "gse")
    if glide and (p % 2 or (diagonal and (k - axis) % 2) or (not diagonal and k % 2)):
        raise ValueError("incompatible glide")

    def point(u, r):
        if diagonal:
            if (r + u) % 2:
                raise ValueError("not an integral cell")
            return (r + u) // 2, (r - u) // 2
        return u, r

    groups = defaultdict(list)
    offset = scale * k * phase
    for r in range((blank - offset + p - 1) // p, (space - 1 - offset) // p + 1):
        for u in range(lower, upper + 1):
            if diagonal and (r + u) % 2:
                continue
            # For a pure reflection the two cells in this phase are identical.
            # For a glide the partner is in another phase, so keep both.
            representative = min(u, axis - u) if axis is not None and not glide else u
            groups[representative, r].append((u, r))
    bits = len(groups)
    if bits > maximum:
        raise ValueError(("too many initial bits", bits, rule, width, edge, goal))
    initial = {}
    for locations, variable in zip(groups.values(), variables(bits), strict=True):
        for ur in locations:
            initial[ur] = variable
    start = {point(u, r): mask for (u, r), mask in initial.items()}
    universe = (1 << (1 << bits)) - 1
    good = universe
    cells = start
    activity = defaultdict(int)
    rule = rule_sets(rule)
    for step in range(p):
        t = phase + step
        if glide and step == p // 2:
            half = {point(axis - u, r - scale * k // 2): mask for (u, r), mask in initial.items()}
            good = agree(good, cells, half)
        allowed = {}
        for (x, y), mask in cells.items():
            u, r = (x - y, x + y) if diagonal else (x, y)
            w = p * r + scale * k * t
            if lower <= u <= upper and blank <= w < space:
                activity[w // tile] |= mask
                allowed[x, y] = mask
            else:
                good &= ~mask
        cells = evolve(allowed, rule, universe)
    target = {(x - (k if diagonal else 0), y - k): mask for (x, y), mask in start.items()}
    good = agree(good, cells, target) & activity[blank // tile]
    # Count each board at the first bound including its full closing window.
    histogram = {}
    for w in sorted(activity, reverse=True):
        hits = good & activity[w]
        if hits:
            histogram[w + 1 + blank // tile] = hits.bit_count()
            good &= ~hits
    if good:
        raise AssertionError("active board has no last cell")
    return bits, histogram


def cases():
    for rule, k, p, diag, width, left, goal in TILES:
        if p == 4 and k == 2 and left == "gso":
            width = 5  # The width-6 problem has 28 free initial bits.
        yield rule, k, p, diag, width, left, goal
    # Additional rules with no supplied answer. Include both a single
    # period and a double period of the ordinary Life glider.
    for rule in ("B3/S23", "B36/S23", "B3/S12", "B2/S", "B36/S245"):
        for k, p, width, edge, goal in [(1, 4, 6, "bg", 25), (1, 4, 4, "odd", 24),
                                         (2, 8, 4, "gso", 24), (2, 8, 6, "bg", 24),
                                         (1, 6, 5, "gse", 35), (2, 6, 4, "gso", 19)]:
            yield rule, k, p, True, width, edge, goal


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("--rotate", action="store_true", help="enumerate again from each other physical phase")
    args = parser.parse_args()
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(["rule", "k", "p", "diagonal", "width", "left", "goal", "initial_bits",
                     "valid_boards", "first_W", "histogram", "checks", "other_phase_bits"])
    outcomes = Counter()
    with tempfile.TemporaryDirectory() as tmp:
        for problem in cases():
            rule, k, p, diagonal, width, edge, goal = problem
            bits, histogram = enumerate_boards(*problem[:-1], goal + 1)
            # On a translating periodic orbit, giving ANY one phase
            # determines all the others. The numbers of assignments in
            # the input boxes can differ, the output histograms cannot.
            others = []
            if args.rotate:
                for phase in range(1, p):
                    n, check = enumerate_boards(*problem[:-1], goal + 1, phase=phase)
                    if check != histogram:
                        raise ValueError((problem, phase, histogram, check))
                    others.append(n)
            first = min(histogram, default=0)
            case = (rule, k, p, width, edge, "bg")
            queries = 0
            for bound in (goal - 1, goal, goal + 1):
                expected = first if first <= bound else 0
                for workers, variant in [(1, (3, 0, 0, 3 * p)), (3, (3, 3, 1, p + 1))]:
                    outcomes += run(args.solver.resolve(), Path(tmp), case, diagonal, bound,
                                    expected, workers, variant)
                    queries += 1
            data = "/".join(f"{w}={histogram[w]}" for w in sorted(histogram))
            output.writerow([rule, k, p, int(diagonal), width, edge, goal, bits,
                             sum(histogram.values()), first, data, queries, "/".join(map(str, others))])
            sys.stdout.flush()
    print(dict(outcomes), file=sys.stderr)


if __name__ == "__main__":
    main()
