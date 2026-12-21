"""Direct whole-plane examples for small orthogonal strips.

Each strip has two independent cells per row. Neighborhood classes are
given by literal representatives in row-major order. No solver tables
or parsed rule strings participate in enumeration.
"""
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'adaptive'))
from three_eighths import classes, OFFSETS


CASES = [
    ('B3aei5i/S2a3e4i5y', 2, 6, 22,
     classes((5, 7, 8), (3, 5, 7), (2, 5, 8), (0, 1, 3, 6, 7)),
     classes((7, 8), (3, 5, 7), (3, 5, 6, 8), (0, 2, 3, 5, 7))),
    ('B2cik3aeij/S1e3y4e', 2, 8, 34,
     classes((6, 8), (1, 7), (0, 7), (5, 7, 8), (3, 5, 7), (2, 5, 8), (1, 3, 6)),
     classes((7,), (1, 6, 8), (1, 3, 5, 7))),
    ('B2ce4t/S01c2ce6i', 3, 9, 27,
     classes((6, 8), (5, 7), (1, 6, 7, 8)),
     classes((), (8,), (6, 8), (5, 7), (0, 2, 3, 5, 6, 8))),
]

# 4c/9 in an even strip of physical width four. The center line
# passes between cells, so the independent columns occur twice each.
FOUR_NINTHS = (
    'B2k3aij5r/S1ce2aek3r4a', 4, 9, 71,
    classes((0, 7), (5, 7, 8), (2, 5, 8), (1, 3, 6), (0, 2, 3, 5, 8)),
    classes((8,), (7,), (7, 8), (5, 7), (0, 7), (1, 6, 7), (1, 2, 5, 8)),
)


def evolve(live, birth, survival):
    area = live | {(x + dx, y + dy) for x, y in live for dx, dy in OFFSETS}
    out = set()
    for x, y in area:
        local = frozenset((dx, dy) for dx, dy in OFFSETS if (x+dx, y+dy) in live)
        if local in (survival if (x, y) in live else birth):
            out.add((x, y))
    return out


def translated(live):
    a, b = min(live)
    return {(x-a, y-b) for x, y in live}


def enumerate_strip(k, p, bound, birth, survival, even=False):
    # d*y+j*t ties gcd(k,p) physical phases at each W. The first
    # activity can be in any of them, so try blank leading rows too.
    d, j = p // gcd(k, p), k // gcd(k, p)
    columns = range(-1, 3 if even else 2)
    height = (bound - 4*d + d-1) // d
    for seed in range(1, 1 << (2*height)):
        live = {(x, y+2) for y in range(height) for x in columns
                if seed & (1 << (2*y+max(-x, x-int(even))))}
        first, last = bound, 0
        phases = []
        for t in range(p):
            if not live or any(x not in columns or not 2*d <= d*y+j*t < bound-2*d for x, y in live):
                break
            first = min(first, min(d*y+j*t for _, y in live))
            last = max(last, max(d*y+j*t for _, y in live))
            phases.append(live)
            live = evolve(live, birth, survival)
        else:
            if first == 2*d and live == {(x, y-k) for x, y in phases[0]}:
                period = next((t for t in range(1, p) if translated(phases[t]) == translated(phases[0])), p)
                yield last+1+2*d, period, phases


if __name__ == '__main__':
    for rule, *settings in [*CASES, FOUR_NINTHS]:
        returns = list(enumerate_strip(*settings, even=rule == FOUR_NINTHS[0]))
        print(rule, [(w, p) for w, p, _ in returns])
