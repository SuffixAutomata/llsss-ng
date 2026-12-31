"""Widen each history present in only some h=1923 queues, then try to extend it."""
import argparse
import csv
from functools import cache
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from active import collect, modes, trajectory
from measure import read, run, write
from seeds import create, encode, here, literal, records, replace, seeds

counts = ('rounds choices probes rejected capped row_loops duplicates deepest_prefix frontier_count').split()


@cache
def inverse(a, b, image):
    return tuple(x for x in range(1024) if literal(a, b, x) == image)


def widen(family, suffix):
    path = tuple(map(int, (here/f'{family}.rows').read_text().split())) + suffix
    assert len(path) == 1923 and len(suffix) == 25 and all(0 <= x < 1024 for x in suffix)
    for i in range(1898, len(path)):
        assert literal(path[i-16], path[i-8], path[i]) == path[i-5]
    # The first five images are already fixed. Drop all lookahead
    # restrictions and the lexical cursor, even on an interrupted probe.
    domains = tuple(inverse(path[j-16], path[j-8], path[j-5]) for j in range(5))
    assert all(domains)
    return path, domains


def encode_numbers(values):
    return ' '.join(map(str, values))


def from_queues(root, ship):
    for family in seeds:
        source = root/'active' if (root/'active').is_dir() else root/f'active-{family.lower()}'
        queues = {m: collect(family, 1923, read(source/f'{family}-1-{m}'/'follow'), ship) for m in modes}
        assert queues['grid'] == queues['cutoff'] == queues['off']
        keys = [set(q) for q in queues.values()]
        disputed = sorted(set.union(*keys) - set.intersection(*keys))
        if family == 'A':
            disputed.insert(0, tuple(ship[1898:1923]))
        for suffix in disputed:
            owners = {m: q[suffix] for m, q in queues.items() if suffix in q}
            _, domains = widen(family, suffix)
            for _, lists in owners.values():
                assert all(set(xs) <= set(ys) for xs, ys in zip(lists, domains, strict=True))
            yield dict(family=family, suffix=encode_numbers(suffix), owners=' '.join(owners),
                       states=len(set(owners.values())), control=int(len(owners) == len(modes)))


def main(args):
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=False)
    create(args.original, output/'seeds')
    ship = tuple(trajectory(here.parent/'ships/b36s245-3c8-w20even-span2120.rle')[-1])
    if args.collect:
        targets = from_queues(args.collect, ship)
    else:
        with (here/'results/resolve.csv').open() as stream:
            targets = list(csv.DictReader(stream))
    rows = []
    for i, row in enumerate(targets):
        family = row['family']
        path, domains = widen(family, tuple(map(int, row['suffix'].split())))
        control = int(row['control'])
        assert control == (path == ship[:1923])
        seed = output/f'{family}-{i}.frontier'
        template = (output/'seeds'/f'{family}.frontier').read_bytes()
        seed.write_bytes(replace(template, encode(path, (), domains)))
        assert list(records(seed)) == [(path, (), domains)]
        result = run(args.original, output/f'{family}-{i}', [
            'llsss', '--load', seed, '--threads', 1, '--frontier-cache', 0, '--frontier-pairs', 0,
            '--frontier-order', 'chronological', '--frontier-step', 1, '--frontier-lookahead', 38,
            '--frontier-until', 1939, '--max-memory', '512MiB', '--phase-timings', '--phase-progress',
            '--save', 'pause', '--savedir', 'saves', '--partials', 'none', '--partial-output', 'ship.rle'])
        if control:
            assert result['reason'] == 'row_limit'
            assert any(p == ship[:1939] for p, _, _ in records(Path(result['checkpoint'])))
        else:
            assert result['reason'] == 'exhausted' and not result['frontier_count']
        if not args.collect:
            assert all(int(row[k]) == result[k] for k in counts)
        row['domain_sizes'] = encode_numbers(map(len, domains))
        row.update({k: result[k] for k in [*counts, 'reason', 'wall', 'user', 'system', 'max_rss_bytes']})
        print(family, i, result['reason'], result['rounds'], result['choices'], flush=True)
        rows.append(row)
    write(output/'resolve.csv', rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('original', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--collect', type=Path, help='read raw active queues instead of published suffixes')
    main(parser.parse_args())
