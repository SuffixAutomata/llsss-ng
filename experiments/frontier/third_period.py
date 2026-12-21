"""Measure exact and relaxed consistency of hidden rows on even-20 inputs.

Fix a first period X. Each edge of the five-component cycle gives
possible second-period rows U. For a third period, two adjacent edges
must agree on U. Count the effect of enforcing each pair separately,
then of requiring a single closed assignment around the entire cycle.
This is an offline oracle. It does not change search order or pruning.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

from replay_families import factors, inverse
from replay_policy import advance, partition, records


def witnesses(b, j, src, dest, lookup):
    # dest[-1] is always offset j+3. If j < 3 the second row at
    # offset j+5 has to give the same row u as the first equation uses.
    for u in lookup(b[j], src[0], dest[-1]):
        if j >= 3:
            yield (u,)
        else:
            for v in lookup(b[j+5], src[1], u):
                yield u, v


def closed_paths(graph):
    """Visit each complete X exactly once, regardless of its U witnesses."""
    seed = min(range(5), key=lambda i: len(graph[i]))
    steps = [(seed+3*i) % 5 for i in range(5)]
    selected = [None]*5
    for start in graph[seed]:
        paths = [None]*5
        allowed = {start}
        for j in reversed(steps):
            paths[j] = {x: neighbors.keys() & allowed for x, neighbors in graph[j].items()}
            allowed = {x for x, choices in paths[j].items() if choices}
        if start not in allowed:
            continue

        def visit(i, src):
            j = steps[i]
            selected[j] = src
            if i == 4:
                yield tuple(selected)
            else:
                for dest in paths[j][src]:
                    yield from visit(i+1, dest)

        yield from visit(0, start)


def closes(links):
    """Each integer is the bit set of possible next U witnesses."""
    seed = min(range(5), key=lambda i: len(links[i]))
    for start, active in enumerate(links[seed]):
        for i in range(1, 5):
            step = links[(seed+i) % 5]
            result = 0
            while active:
                bit = active & -active
                result |= step[bit.bit_length()-1]
                active ^= bit
            active = result
            if not active:
                break
        if active & (1 << start):
            return True
    return False


def analyze(path, bound, domains, kept, probed, reached, trials=None):
    b = path[-8:]
    components = [stored for _, stored in factors(path, domains)]
    return classify(b, components, bound, kept, probed, reached, inverse, trials)


def classify(b, components, bound, kept, probed, reached, lookup, trials=None):
    graph = [defaultdict(dict) for _ in range(5)]
    for j, layer in enumerate(components):
        for src in layer:
            for dest in components[(j+3) % 5]:
                options = tuple(witnesses(b, j, src, dest, lookup))
                if options:
                    graph[j][src][dest] = options

    counts = Counter()
    touched = set()

    @lru_cache(maxsize=None)
    def adjacent(j, first, middle, last):
        source = graph[j][first][middle]
        target = graph[(j+3) % 5][middle][last]
        counts['domain_products'] += len(source)*len(target)
        # The same through test as in the second period, now with X
        # and U as input. V variables of different links are disjoint.
        masks = []
        for u in source:
            mask = 0
            for i, v in enumerate(target):
                vs = lookup(first[0], u[0], v[-1])
                if vs and (j >= 3 or any(lookup(first[1], u[1], w) for w in vs)):
                    mask |= 1 << i
            masks.append(mask)
        return tuple(masks) if any(masks) else ()

    for parts in closed_paths(graph):
        x = tuple(part[0] for part in parts) + tuple(part[1] for part in parts[:3])
        if x[:len(bound)] < bound[:8]:
            continue
        counts['band'] += 1
        active = x in kept
        counts['projected'] += active
        cost = trials[x] if active and trials is not None else 0
        counts['trials'] += cost
        links = []
        for j in (0, 3, 1, 4, 2):
            key = j, parts[j], parts[(j+3) % 5], parts[(j+1) % 5]
            if active:
                touched.add(key)
                counts['kept_requests'] += 1
            link = adjacent(*key)
            if not link:
                break
            links.append(link)
        if len(links) < 5:
            counts['saved_triple'] += cost
            counts['saved_exact'] += cost
            continue
        counts['triple'] += 1
        counts['projected_triple'] += active
        if closes(links):
            counts['exact'] += 1
            counts['projected_exact'] += active
            counts['probed_exact'] += x in probed
            counts['reached_exact'] += x in reached
        else:
            counts['saved_exact'] += cost

    cache = adjacent.cache_info()
    counts['requests'] = cache.hits + cache.misses
    counts['distinct'] = cache.misses
    counts['kept_distinct'] = len(touched)
    adjacent.cache_clear()
    if (len(kept), len(probed), len(reached)) != (
            counts['projected'], counts['probed_exact'], counts['reached_exact']):
        raise AssertionError((len(kept), len(probed), len(reached), counts))
    keys = ('band triple exact projected projected_triple projected_exact probed_exact '
            'reached_exact requests distinct domain_products kept_requests kept_distinct')
    if trials is not None:
        keys += ' trials saved_triple saved_exact'
    return {key: counts[key] for key in keys.split()}


def replay(args, part, trace):
    with TemporaryDirectory() as folder:
        root = Path(folder)
        seed = partition(args, root, part)
        h = seed['frontier_height']
        marks = []
        for step, probe in ((8, 0), (8, 16), (16, 0)):
            args.step = step
            layer, metrics = advance(args, root, f'd{step}p{probe}', seed, 'projected', probe)
            if int(metrics[6]):
                raise ValueError('a capped probe does not certify a 24-row trajectory')
            families = defaultdict(set)
            if layer['frontier_count']:
                for path, _, _ in records(Path(layer['checkpoint'])):
                    families[path[:h]].add(path[h:h+8])
            marks.append(families)
        for i, (path, bound, domains) in enumerate(records(Path(seed['checkpoint']))):
            trials = None
            if trace is not None:
                entries = trace.pop((part, i), {})
                assert entries.keys() == marks[0][path]
                assert {x for x, (_, kept) in entries.items() if kept} == marks[1][path]
                trials = {x: cost for x, (cost, _) in entries.items()}
            row = analyze(path, bound, domains, *(m[path] for m in marks), trials)
            yield dict(part=part, record=i, h=h, **row)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--parts', type=int, default=512)
    parser.add_argument('--part', type=int, nargs='+', default=[197, 315])
    parser.add_argument('--timeout', type=int, default=300)
    parser.add_argument('--trace', type=Path, help='per-prefix probe costs from audit_joins --trace')
    args = parser.parse_args()
    args.binary, args.checkpoint = args.binary.resolve(), args.checkpoint.resolve()
    trace = None
    if args.trace:
        trace = defaultdict(dict)
        with args.trace.open() as stream:
            for line in stream:
                part, i, *x, cost, kept = map(int, line.split())
                assert len(x) == 8 and tuple(x) not in trace[part, i]
                trace[part, i][tuple(x)] = (cost, kept)
    with args.output.open('x') as stream:
        writer = None
        for part in args.part:
            total = Counter()
            for row in replay(args, part, trace):
                if writer is None:
                    writer = csv.DictWriter(stream, list(row), lineterminator='\n')
                    writer.writeheader()
                total.update(row)
                writer.writerow(row)
            stream.flush()
            print(part, total['band'], total['triple'], total['exact'], flush=True)
    assert not trace


if __name__ == '__main__':
    main()
