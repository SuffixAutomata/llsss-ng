"""Measure the work of the next round using only predictors from this one.

Use the same partitions as third_period.py. The first step is eight rows
with a 16-row probe. For each surviving record, count the trials in a
subsequent 16-row chronological step with automatic joins and 40 rows of
probing. Check the per-record totals against a normal solver invocation.
"""
from argparse import ArgumentParser
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from io import StringIO
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from replay_families import encode
from replay_policy import advance, partition, records


def replay(args, part, trace):
    with TemporaryDirectory() as folder:
        root = Path(folder)
        seed = partition(args, root, part)
        h = seed['frontier_height']
        ids = {path: i for i, (path, _, _) in enumerate(records(Path(seed['checkpoint'])))}
        assert len(ids) == seed['frontier_count']
        args.step = 8
        layer, first = advance(args, root, 'first', seed, 'projected', 16)
        if int(first[6]):
            raise ValueError('sample contains a capped first probe')
        children = list(records(Path(layer['checkpoint']))) if layer['frontier_count'] else []
        population = Counter(ids[path[:h]] for path, _, _ in children)
        family_cost = Counter()
        hits = {}
        for (parent, x), (cost, kept) in trace.items():
            family_cost[parent] += cost
            if kept:
                hits[parent, x] = cost
        assert sum(family_cost.values()) == int(first[1])
        assert len(hits) == len(children)
        if not children:
            return
        args.step = 16
        _, totals = advance(args, root, 'next', layer, 'chronological', 40)
        lines = ''.join(encode(part, i, *record) for i, record in enumerate(children))
        trial = subprocess.run([args.audit, '--next'], input=lines, text=True, check=True,
                               stdout=subprocess.PIPE, timeout=args.timeout)
        data = list(csv.DictReader(StringIO(trial.stdout)))
        assert len(data) == len(children)
        for key, index in [('choices', 0), ('probes', 1), ('generated', 2), ('out', 3), ('capped', 6)]:
            assert sum(int(r[key]) for r in data) == int(totals[index]), (part, key)
        for i, (path, bound, domains) in enumerate(children):
            parent = ids[path[:h]]
            row = data[i]
            assert int(row['part']) == part and int(row['record']) == i
            first_list = domains[0]
            remaining = len(first_list)-bisect_left(first_list, bound[0] if bound else 0)
            yield dict(part=part, record=i, h=h+8, parent=parent, family=population[parent],
                       family_probes=family_cost[parent], own_probe=hits.pop((parent, path[h:])),
                       proof=len(bound), next_rows=len(first_list), remaining=remaining,
                       all_rows=sum(map(len, domains)), **{k: row[k] for k in
                       ('choices', 'probes', 'generated', 'out', 'capped')})
        assert not hits


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--audit', type=Path, required=True)
    parser.add_argument('--trace', type=Path, required=True)
    parser.add_argument('--parts', type=int, default=512)
    parser.add_argument('--part', type=int, nargs='+', default=[197, 315])
    parser.add_argument('--timeout', type=int, default=300)
    parser.add_argument('--archive', type=Path)
    args = parser.parse_args()
    args.binary, args.checkpoint = args.binary.resolve(), args.checkpoint.resolve()
    trace = defaultdict(dict)
    with args.trace.open() as stream:
        for line in stream:
            part, i, *x, cost, kept = map(int, line.split())
            trace[part][i, tuple(x)] = (cost, kept)
    with args.output.open('x') as stream:
        writer = None
        for part in args.part:
            for row in replay(args, part, trace[part]):
                if writer is None:
                    writer = csv.DictWriter(stream, list(row), lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)
            stream.flush()
            print(part, 'verified', flush=True)


if __name__ == '__main__':
    main()
