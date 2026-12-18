"""Count row orders within one period that bound the number of consecutive eliminated rows."""

import argparse
from functools import lru_cache
from math import gcd


def jumps(k, p):
    tile = gcd(k, p)
    phases = [k * t % p + t // (p // tile) for t in range(p)]
    if sorted(phases) != list(range(p)):
        raise ValueError("invalid phase order")
    steps = [(j, i, (i - j) % p) for j, i in zip(phases, phases[1:] + phases[:1])]
    if sum(d for _, _, d in steps) != k * p:
        raise ValueError("invalid displacement")
    return steps


def count(k, p, limit):
    """Return viable cuts, directed moves and paths between the two aligned cuts."""
    steps = jumps(k, p)
    full = (1 << p) - 1
    degrees = {}

    @lru_cache(None)
    def paths(assigned):
        # The first unknown in phase i is at i or at i+p.
        first = [i + (p if assigned >> i & 1 else 0) for i in range(p)]
        gaps = [first[j] + d - first[i] for j, i, d in steps]
        if any(x not in (0, p) for x in gaps):
            return 0
        # A run can straddle the wrap from the last phase to the first.
        run = 0
        for gap in gaps + gaps:
            run = run + 1 if gap else 0
            if run > limit:
                return 0
        if assigned == full:
            degrees[full] = 0
            return 1
        total = 0
        for i in range(p):
            if not assigned >> i & 1:
                ways = paths(assigned | (1 << i))
                if ways:
                    degrees[assigned] = degrees.get(assigned, 0) + 1
                    total += ways
        return total

    total = paths(0)
    return len(degrees), sum(degrees.values()), total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("velocities", nargs="*", default=["2c7", "3c7", "2c8", "3c8"])
    args = parser.parse_args()
    print("velocity  limit  cuts  moves  orders")
    for name in args.velocities:
        num, den = name.split("c")
        k, p = int(num or 1), int(den)
        if not 0 < k < p <= 8:
            parser.error("expected an orthogonal 0 < k < p <= 8")
        for limit in range(1, k + 1):
            nodes, edges, orders = count(k, p, limit)
            print(f"{name:>8} {limit:6} {nodes:5} {edges:6} {orders:7}")


if __name__ == "__main__":
    main()
