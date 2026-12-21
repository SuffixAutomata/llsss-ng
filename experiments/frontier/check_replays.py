"""Independent small checks of the even-20 replay statistics."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from random import Random

def literal(a, b, c):
    live = set()
    for y, row in enumerate((a, b, c)):
        for x in range(10):
            if (row >> x) & 1:
                live.update(((x, y), (-1-x, y)))
    result = 0
    for x in range(11):
        n = sum((x+dx, 1+dy) in live for dx, dy in product(range(-1, 2), repeat=2) if dx or dy)
        if n in ((2, 4, 5) if (x, 1) in live else (3, 6)):
            result |= 1 << x
    return result


def check_physics(rng):
    from replay_families import inverse

    for _ in range(32):
        a, b = rng.randrange(1024), rng.randrange(1024)
        images = defaultdict(list)
        for c in range(1024):
            images[literal(a, b, c)].append(c)
        for z in range(1024):
            assert inverse(a, b, z) == tuple(images[z])


def flatten(parts):
    return tuple(w[0] for w in parts) + tuple(w[1] for w in parts[:3])


def check_products(rng):
    from phase_cost import observed
    from replay_families import at_least, column_product

    for _ in range(120):
        components = [
            {tuple(rng.randrange(16) for _ in range(1+(j < 3))) for _ in range(rng.randrange(1, 5))}
            for j in range(5)]
        words = [flatten(v) for v in product(*components)]
        bound = rng.choice(words)[:rng.randrange(9)]
        assert at_least(components, bound) == sum(w[:len(bound)] >= bound for w in words)
        sides = defaultdict(lambda: (set(), set()))
        for w in words:
            l, r = sides[tuple((x >> 1) & 3 for x in w)]
            l.add(tuple(x & 1 for x in w))
            r.add(tuple(x >> 3 for x in w))
        sizes = [(len(l), len(r)) for l, r in sides.values()]
        assert column_product(components, 1) == (
            len(sides), sum(a*b for a, b in sizes), sum(min(a+b, a*b) for a, b in sizes))

        sample = [w for w in words if w[:len(bound)] >= bound and rng.randrange(3) == 0]
        graph = observed(sample, bound)
        pairs = [{(w[j::5], w[(j+3) % 5::5]) for w in sample} for j in range(5)]
        closed = [w for w in words if all((w[j::5], w[(j+3) % 5::5]) in pairs[j] for j in range(5))]
        assert len(closed) == graph['closure']
        assert sum(w[:len(bound)] >= bound for w in closed) == graph['allowed']


def check_cycles(rng):
    from phase_cost import second_period
    from third_period import classify

    # Choose arbitrary binary vertical rules. Enumerate literal X,U,V
    # periods independently of the cycle decomposition, including cases
    # where no simultaneous choice of all the hidden witnesses exists.
    words = list(product(range(2), repeat=8))
    tested = 0
    for mask in range(0, 256, 3):
        def f(a, b, c):
            return (mask >> (4*a+2*b+c)) & 1

        def lookup(a, b, z):
            return tuple(c for c in range(2) if f(a, b, c) == z)

        @lru_cache(maxsize=None)
        def following(a, b):
            return [w for w in words if all(f(a[j], b[j], w[j]) == (b+w)[j+3] for j in range(8))]

        a, b = rng.choice(words), rng.choice(words)
        xs = following(a, b)
        if not xs:
            continue
        components = [{x[j::5] for x in xs} for j in range(5)]
        assert set(map(flatten, product(*components))) == set(xs)
        bound = rng.choice(xs)[:rng.randrange(9)]
        allowed = [x for x in xs if x[:len(bound)] >= bound]
        two = {x for x in allowed if following(b, x)}
        three = {x for x in two if any(following(x, u) for u in following(b, x))}
        assert second_period(b, components, bound, lookup)['band_allowed'] == len(two)
        result = classify(b, components, bound, two, three, three, lookup)
        assert (result['band'], result['exact']) == (len(two), len(three))
        assert result['band'] >= result['triple'] >= result['exact']
        tested += 1
    assert tested > 10
    return tested


if __name__ == '__main__':
    random = Random(2901)
    check_physics(random)
    check_products(random)
    print('Passed 32 physical inverse tables, 120 product tests and',
          check_cycles(random), 'nonempty three-period tests')
