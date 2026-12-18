"""Whole-plane oracle for the small isotropic 3c/8 positive control."""

from collections import Counter


RULE = "B2e3ai4r5i/S2ace3ejnq4ij"
CASE = (RULE, 3, 8, 5, "odd", 55)


def orbit(indices):
    # Indices number the nine cells of a 3 x 3 neighborhood in reading
    # order, starting at 0. Index 4 is handled as the old center state.
    cells = [(i % 3 - 1, i // 3 - 1) for i in indices]
    for _ in range(4):
        for sign in (1, -1):
            yield frozenset((sign * x, y) for x, y in cells)
        cells = [(-y, x) for x, y in cells]


def classes(*patterns):
    return {q for pattern in patterns for q in orbit(pattern)}


# One representative per named class, in the order of the rule string.
BIRTH = classes((5, 7), (5, 7, 8), (2, 5, 8), (1, 3, 6, 7), (0, 1, 3, 6, 7))
SURVIVAL = classes((7, 8), (6, 8), (5, 7), (3, 5, 7), (1, 3, 6), (5, 6, 8),
                   (0, 5, 8), (3, 5, 6, 8), (1, 3, 5, 6))
OFFSETS = [(x, y) for x in range(-1, 2) for y in range(-1, 2) if x or y]


def step(live):
    area = live | {(x + dx, y + dy) for x, y in live for dx, dy in OFFSETS}
    result = set()
    for x, y in area:
        neighbors = frozenset((dx, dy) for dx, dy in OFFSETS if (x + dx, y + dy) in live)
        if neighbors in (SURVIVAL if (x, y) in live else BIRTH):
            result.add((x, y))
    return result


def verify(phases):
    if len(phases) != 8 or not phases[0]:
        raise AssertionError("expected eight nonempty phases")
    for t in range(8):
        target = phases[t + 1] if t < 7 else {(x, y - 3) for x, y in phases[0]}
        if step(phases[t]) != target:
            raise AssertionError(("wrong evolution at phase", t))


def enumerate_strip():
    # At W=55 every live cell lies at 16 <= 8*y + 3*t < 39.
    # At t=0 this gives three possible rows with three free bits each.
    histogram = Counter()
    for seed in range(1 << 9):
        if not seed & 7:
            continue  # the first tile must be active
        initial = {(x, y) for x in range(-2, 3) for y in range(2, 5)
                   if seed & (1 << (3 * (y - 2) + abs(x)))}
        cells = initial
        last = 0
        for t in range(8):
            if not cells or any(abs(x) > 2 or not 16 <= 8*y + 3*t < 39 for x, y in cells):
                break
            last = max(last, max(8*y + 3*t for _, y in cells))
            cells = step(cells)
        else:
            if cells == {(x, y - 3) for x, y in initial}:
                histogram[last + 17] += 1
    return dict(histogram)


if __name__ == "__main__":
    print(RULE, enumerate_strip())
