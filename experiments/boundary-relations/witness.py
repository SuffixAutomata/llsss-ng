"""Recover a totalistic c/4 boundary join from four emitted physical phases."""

import argparse
from math import prod
from pathlib import Path
import re

from montage import recover, verify
from rolling_oracle import rule_sets


def domains(columns, cut, rows, p=4, rule="B3/S23"):
    # Deliberately enumerate the entire column. This code does not use the
    # solver's phase links or its compiler. The phase of row q is q mod p.
    groups = [[j for j in range(rows) if (cut + j) % p == t] for t in range(p)]
    allowed_counts = rule_sets(rule)
    for i, (a, b, c) in enumerate(zip(columns, columns[1:], columns[2:])):
        # Hold B,C fixed. Each neighbor count at B has three
        # contributions left to add, from the free column A.
        tests = []
        for q in range(cut, len(b)):
            offsets = (q - 2*p, q - p, q)
            base = sum(b[r] + c[r] for r in offsets) - b[q - p]
            tests.append((*offsets, base, b[q - p], b[q - p + 1]))
        trial = list(a)

        def accepted():
            for x, y, z, n, now, want in tests:
                neighbors = n + trial[x] + trial[y] + trial[z]
                if (neighbors in allowed_counts[now]) != want:
                    return False
            return True

        if not accepted():
            raise ValueError(("invalid triple", i))
        allowed = [set() for _ in groups]
        total = 0
        for value in range(1 << rows):
            for j in range(rows):
                trial[cut + j] = (value >> j) & 1
            if accepted():
                total += 1
                for projection, group in zip(allowed, groups):
                    projection.add(sum(trial[cut + j] << index for index, j in enumerate(group)))
        # The relation is always contained in the product of its projections.
        # Equal cardinalities prove the reverse inclusion for this instance.
        if total != prod(len(values) for values in allowed):
            raise ValueError(("not a Cartesian product", i, total, allowed))
        yield i, total, [sum(1 << n for n in values) for values in allowed]


def inspect(text, width, cut, rows, left="odd"):
    p = 4
    height = int(re.search(r"#C llsss completion height=(\d+) geometry=c4-f2b", text)[1])
    bound = cut + rows + 2*p
    if not (width > 2 and cut > 2*p and 0 <= rows <= 4*p and height <= bound):
        raise ValueError("invalid example")
    rule = re.search(r"rule\s*=\s*(B\d*/S\d*)", text)[1]
    inputs = text, rule, 1, p, width, left, False, height
    populations = verify(*inputs)
    phases = recover(*inputs)
    if left == "odd" and any((-x, y) not in cells for cells in phases for x, y in cells):
        raise ValueError("not odd-symmetric")
    print(f"Width {width}, return {height}, populations {populations}, query through {bound}")
    board = [[0] * width for _ in range(bound)]
    for t, cells in enumerate(phases):
        for x, y in cells:
            if left == "bg" and x < 2:
                raise ValueError("live cell on the left background")
            if x >= 0:
                q = p*y + t
                if not (2*p <= q < height - 2*p and x < width - 2):
                    raise ValueError("live cell outside search strip")
                board[q][x] = 1
    for q, row in enumerate(board):
        if q in (0, cut, cut + rows):
            print("     " + "-" * width, {0: "old", cut: "free", cut + rows: "forced"}[q])
        print(f"{q:4}", "".join(".O"[bit] for bit in row))
    print("A    count  masks by phase (0, 1, 2, 3)")
    for x, count, masks in domains(list(zip(*board)), cut, rows, rule=rule):
        print(f"{x:2} {count:7}", " ".join(f"{mask:0{4 if rows > 12 else 2}x}" for mask in masks))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rle", type=Path)
    parser.add_argument("width", type=int)
    parser.add_argument("cut", type=int)
    parser.add_argument("rows", type=int)
    parser.add_argument("--left", choices=["odd", "bg"], default="odd")
    args = parser.parse_args()
    inspect(args.rle.read_text(), args.width, args.cut, args.rows, args.left)
