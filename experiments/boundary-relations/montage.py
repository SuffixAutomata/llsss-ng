"""Check finite whole-plane ships using inverse physical strip bounds."""
import re
from itertools import product
from collections import Counter
from rolling_oracle import decode, rule_sets


def recover(text, rule, k, p, width, left, diagonal, h):
    # Integer U and W coordinates. The final complete tile ends just before h.
    if diagonal:
        lo, hi = 0, 2 * width - 1
        reflected = {"odd": 2, "gso": 2, "gse": 3}
    else:
        lo, hi = 0, width - 1
        reflected = {"odd": 0, "even": 1, "gso": 0, "gse": 1}
    if left != "bg":
        lo = min(lo, reflected[left] - hi)
    x0 = 0
    live, total, actual = decode(text)
    if actual != rule or not live:
        raise ValueError("wrong rule or empty board")
    phases = []
    for t in range(p):
        offset = (2 if diagonal else 1) * k * t
        first, last = -(offset // p), (h - 1 - offset) // p
        if diagonal:
            # S = x+y, U = x-y. Both have the same parity.
            xmin = (first + lo + 1) // 2
            xmax = (last + hi) // 2
            ymin = (first - hi + 1) // 2
        else:
            xmin, xmax, ymin = lo, hi, first
        x1 = x0 + xmax - xmin + 1
        cells = {(x - x0 + xmin, y + ymin) for x, y in live if x0 <= x < x1}
        phases.append(cells)
        x0 = x1 + 16
    if x1 != total or sum(map(len, phases)) != len(live):
        raise ValueError(("montage dimensions", x1, total, width, h))
    return phases


def verify(text, rule, k, p, width, left, diagonal, h):
    phases = recover(text, rule, k, p, width, left, diagonal, h)
    allowed = rule_sets(rule)
    for t, cells in enumerate(phases):
        counts = Counter((x + dx, y + dy) for x, y in cells
                         for dx, dy in product(range(-1, 2), repeat=2) if dx or dy)
        next_cells = {z for z in cells | counts.keys() if counts[z] in allowed[z in cells]}
        want = phases[t + 1] if t + 1 < p else {(x - (k if diagonal else 0), y - k) for x, y in phases[0]}
        if next_cells != want:
            raise ValueError((rule, k, p, width, h, t, next_cells ^ want))
        if left in ("gso", "gse") and t < p // 2:
            if diagonal:
                # u=x-y maps to axis-u, and q=x+y decreases by k.
                axis = 2 if left == "gso" else 3
                partner = {(y + (axis - k) // 2, x - (axis + k) // 2) for x, y in cells}
            else:
                axis = 0 if left == "gso" else 1
                partner = {(axis - x, y - k // 2) for x, y in cells}
            if partner != phases[t + p // 2]:
                raise ValueError(("glide", rule, k, p, width, h, t))
    return [len(x) for x in phases]

