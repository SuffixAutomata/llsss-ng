"""Compare physical and projected continuations of saved even-20 records.

All samples start at exactly the same queue. Enumerate only the projected
arms. Count the physical eight-row extension by a product of five small
relations. The two-column seam calculation on that product never expands
the Cartesian product of the five factors.
"""
from argparse import ArgumentParser
from collections import defaultdict
import csv
from functools import lru_cache
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

from replay_policy import advance, partition, records
from report import split
from phase_cost import observed, second_period


BITS = 10
FULL = (1 << (1 << BITS)) - 1
CUTS = range(1, BITS-2)
CENTER = (BITS-2)//2


def triple(row, x):
    """Sum at x-1, x, x+1 with even reflection at the left edge."""
    return ((row >> max(x-1, 0)) & 1) + ((row >> x) & 1) + ((row >> (x+1)) & 1)


# Bit c describes the possible next physical row with encoded value c.
def masks():
    for x in range(BITS+1):
        groups = [0]*4
        for c in range(1 << BITS):
            groups[triple(c, x)] |= 1 << c
        yield tuple(groups)


NEIGHBORS = tuple(masks())


@lru_cache(maxsize=4096)
def born_or_alive(a, b):
    # Include the permanently blank exterior cell. The mirrored cell at
    # x=-1 is already checked by the equation at x=0.
    result = []
    for x, groups in enumerate(NEIGHBORS):
        live = (b >> x) & 1
        allow = (2, 4, 5) if live else (3, 6)
        known = triple(a, x) + triple(b, x) - live
        result.append(sum(mask for n, mask in enumerate(groups) if n+known in allow))
    return tuple(result)


@lru_cache(maxsize=32768)
def inverse(a, b, z):
    possible = FULL
    for i, mask in enumerate(born_or_alive(a, b)):
        possible &= mask if (z >> i) & 1 else ~mask
        if not possible:
            break
    rows = []
    while possible:
        bit = possible & -possible
        possible ^= bit
        rows.append(bit.bit_length()-1)
    return tuple(rows)


def factors(path, domains):
    """First-period physical constraints, with and without the unary lists.

    Early offsets 0..4 have known targets. A late offset 5+j targets
    early offset j. There is no other coupling in these eight equations.
    """
    a, b = path[-16:-8], path[-8:]
    for j, domain in enumerate(domains):
        early = inverse(a[j], b[j], b[j+3])
        allowed = set(domain)
        if not allowed.issubset(early):
            raise ValueError('checkpoint row violates the physical equation')
        if j < 3:
            rows = [(z, late) for z in early for late in inverse(a[j+5], b[j+5], z)]
        else:
            rows = [(z,) for z in early]
        yield rows, [w for w in rows if w[0] in allowed]


def column_product(components, cut=CENTER):
    """Count pairs and entries after taking the full product at each seam.

    For side populations a,b >= 1, min(ab,a+b) is a+b less one exactly
    when a=1 or b=1. Their sums and the counts of these exceptional
    groups all factor over the disjoint components.
    """
    left = right = single_left = single_right = both = groups = pairs = 1
    for rows in components:
        parts = defaultdict(lambda: (set(), set()))
        for w in rows:
            key = tuple((v >> cut) & 3 for v in w)
            l, r = parts[key]
            l.add(tuple(v & ((1 << cut)-1) for v in w))
            r.add(tuple(v >> (cut+2) for v in w))
        sizes = [(len(l), len(r)) for l, r in parts.values()]
        left *= sum(a for a, b in sizes)
        right *= sum(b for a, b in sizes)
        single_left *= sum(a == 1 for a, b in sizes)
        single_right *= sum(b == 1 for a, b in sizes)
        both *= sum(a == b == 1 for a, b in sizes)
        groups *= len(sizes)
        pairs *= sum(a*b for a, b in sizes)
    return groups, pairs, left + right - single_left - single_right + both


def at_least(components, bound):
    """Number of products with first eight rows >= the saved lower bound."""
    parts = list(components)
    larger = 0
    for i, row in enumerate(bound[:8]):
        j = i % 5
        which = i // 5
        other = prod(len(v) for index, v in enumerate(parts) if index != j)
        larger += other*sum(w[which] > row for w in parts[j])
        parts[j] = [w for w in parts[j] if w[which] == row]
        if not parts[j]:
            return larger
    return larger + prod(map(len, parts))


def physical(path, bound, domains):
    full, stored = zip(*factors(path, domains))
    groups, pairs, entries = column_product(full)
    assert pairs == prod(map(len, full))
    _, combined, _ = column_product(stored)
    restricted = prod(map(len, stored))
    eligible = at_least(stored, bound)
    assert eligible <= restricted <= combined <= pairs
    phase = second_period(path[-8:], stored, bound, inverse)
    assert phase['band_total'] <= restricted and phase['band_allowed'] <= eligible
    return dict(physical=pairs, physical_factors=sum(map(len, full)),
                physical_seams=groups, physical_entries=entries,
                unary=restricted, unary_extra=combined-restricted, eligible=eligible, **phase)


def summarize(suffixes, step, cut):
    """Compare a central cut, an earlier prediction and per-family hindsight."""
    count = len(suffixes)
    if not count:
        return dict(count=0, center=0, predicted=0, best=0, extra=0), CENTER
    costs, extra = {}, {}
    for x, _, _, _, more, _, cost in split(suffixes, BITS, 2, step):
        costs[x], extra[x] = cost, more
    chosen = min(CUTS, key=lambda x: (costs[x], abs(x-CENTER), x))
    return (dict(count=count, center=costs[CENTER], predicted=costs[cut],
                 best=costs[chosen], extra=extra[CENTER]), chosen)


def encode(part, i, path, bound, domains):
    data = [part, i, len(path), *path[-16:], len(bound), *bound]
    for domain in domains:
        data.extend([len(domain), *domain])
    return ' '.join(map(str, data))+'\n'


def export_seeds(args):
    """Write individual inputs for the independent join instrumentation."""
    with args.output.open('x') as stream:
        for part in args.part:
            with TemporaryDirectory() as folder:
                seed = partition(args, Path(folder), part)
                for i, (path, bound, domains) in enumerate(records(Path(seed['checkpoint']))):
                    stream.write(encode(part, i, path, bound, domains))


def families(args, part):
    with TemporaryDirectory() as folder:
        root = Path(folder)
        seed = partition(args, root, part)
        h = seed['frontier_height']
        data = {}
        bounds = {}
        for path, bound, domains in records(Path(seed['checkpoint'])):
            if len(path) != h or path in data:
                raise ValueError('need unique full input paths at one depth')
            data[path] = dict(part=part, record=len(data), h=h, proof=len(bound),
                              next_rows=len(domains[0]), **physical(path, bound, domains))
            bounds[path] = bound
        assert len(data) == seed['frontier_count']
        predicted = {path: CENTER for path in data}
        for step, probe in [(4, 0), (8, 0), (8, 16), (16, 0), (16, 16)]:
            args.step = step
            tag = f'd{step}p{probe}'
            result, metrics = advance(args, root, tag, seed, 'projected', probe)
            rows = defaultdict(list)
            if result['frontier_count']:
                for path, _, _ in records(Path(result['checkpoint'])):
                    rows[path[:h]].append(path[h:])
            assert sum(map(len, rows.values())) == result['frontier_count']
            assert rows.keys() <= data.keys()
            print(part, tag, 'trials', metrics[0], 'output', metrics[3],
                  'capped', metrics[6], flush=True)
            for path, record in data.items():
                summary, chosen = summarize(rows.get(path, []), step, predicted[path])
                if step == 4:
                    predicted[path] = record['cut4'] = chosen
                if step == 8:
                    summary.update(observed(rows.get(path, []), bounds[path]))
                    assert summary['allowed'] <= record['band_allowed']
                record.update({tag+'_'+key: value for key, value in summary.items()})
        yield from data.values()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--parts', type=int, default=512)
    parser.add_argument('--part', type=int, nargs='+', default=[197, 315])
    parser.add_argument('--timeout', type=int, default=300)
    parser.add_argument('--export', action='store_true', help='write the inputs for audit_joins.cpp')
    args = parser.parse_args()
    args.binary, args.checkpoint = args.binary.resolve(), args.checkpoint.resolve()
    if args.export:
        return export_seeds(args)
    with args.output.open('x') as stream:
        writer = None
        for part in args.part:
            for row in families(args, part):
                if writer is None:
                    writer = csv.DictWriter(stream, list(row), lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)
            stream.flush()


if __name__ == '__main__':
    main()
