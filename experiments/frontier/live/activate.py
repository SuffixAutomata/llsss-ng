"""Reopen a real inactive partition at its committed depth and take one chronological step."""
import argparse
from collections import Counter
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from cold import digest, inputs
from measure import run, write
from seeds import here, records
from queue_stats import trajectory

# Parent snapshots include several depths. Use disjoint, complete blocks
# at the saved round goal so none of the inputs can be an implicit trial.
# The E20 partition includes the recorded ship ancestor (block 7986).
cases = {
    # parts, part, goal, count, free bits, p-k
    'E20-h1874': (128, 107, 1898, 18793, 10, 5),
    'O25-h28': (1024, 1024, 46, 6313, 13, 5),
    'O21-h330': (32, 32, 346, 2568, 11, 5),
    'L27-h24': (128, 128, 40, 2025, 14, 4),
}


def experiment(args, tag, source, rows):
    folder = args.out/tag
    n, part, goal, count, bits, domains = cases[tag]
    ship = tuple(trajectory(here.parent/'ships/b36s245-3c8-w20even-span2120.rle')[-1]) if tag == 'E20-h1874' else ()
    children = {}
    for storage in ['plain', 'zstd']:
        child = run(args.binary, folder/storage,
                    ['partition', '--load', source.resolve(), '--materialize', '--parts', n,
                     '--part', part, '--output', 'parts', '--', '--frontier-storage', storage])
        assert child['frontier_levels'] == {str(goal): count}
        children[storage] = Path(child['checkpoint'])

    def states(info, dest, storage):
        if info['reason'] == 'exhausted':
            return Counter()
        assert info['reason'] == 'row_limit' and info['frontier_height'] == goal+1
        if storage == 'zstd':
            info = run(args.binary, dest/'decode',
                       ['llsss', '--load', info['checkpoint'], '--frontier-until', 1, '--threads', 1,
                        '--save', 'pause', '--savedir', 'saves', '--frontier-storage', 'plain'])
        out = Counter(records(Path(info['checkpoint']), free_bits=bits, domain_count=domains))
        assert len(out) == info['frontier_count'] and max(out.values()) == 1
        if ship:
            assert any(path == ship[:goal+1] for path, _, _ in out)
        return out

    for pairs in args.pairs:
        reference = {}
        for rep in range(1, args.repeats+1):
            for rebuild in (['off', 'intersect'] if rep % 2 else ['intersect', 'off']):
                for storage in (['plain', 'zstd'] if rep % 2 else ['zstd', 'plain']):
                    dest = folder/f'{pairs}-{rep}-{rebuild}-{storage}'
                    info = run(args.binary, dest, [
                        'llsss', '--load', children[storage], '--frontier-step', 1, '--frontier-until', goal+1,
                        '--frontier-rebuild', rebuild, '--frontier-order', 'chronological',
                        '--frontier-lookahead', args.probe, '--frontier-cache', 0, '--frontier-pairs', pairs,
                        '--threads', 1, '--save', 'pause', '--savedir', 'saves', '--phase-timings',
                        '--phase-progress', '--partials', 'none', '--partial-output', 'ship.rle',
                        '--max-memory', '2GiB'])
                    assert info.get('build_jobs', 0) == (count if rebuild == 'intersect' else 0)
                    out = states(info, dest, storage)
                    if rebuild not in reference:
                        reference[rebuild] = out
                    assert reference[rebuild] == out
                    control = reference['off']
                    old = {path for path, _, _ in control}
                    new = {path for path, _, _ in out}
                    fields = ('wall user system max_rss_bytes choices probes capped frontier_count '
                              'layer_bytes row_replays build_jobs build_refuted build_removed build_rebuild_ns')
                    row = dict(case=tag, part=part, parts=n, start=goal, count=count, probe=args.probe,
                               pairs=pairs, rep=rep, rebuild=rebuild, storage=storage,
                               bytes=children[storage].stat().st_size,
                               missing=len(old-new), extra=len(new-old), states_missing=sum((control-out).values()),
                               **{k: info.get(k, 0) for k in fields.split()})
                    print(tag, pairs, rep, rebuild, storage, info['wall'], info['choices'],
                          info.get('build_refuted', 0), info['frontier_count'], flush=True)
                    rows.append(row)
                    write(args.out/'activate.csv', rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--cases', nargs='+', choices=cases, default=list(cases))
    parser.add_argument('--pairs', nargs='+', choices=['auto', 'scaled', 'delayed', 'selective'], default=['auto', 'scaled'])
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--probe', type=int, default=0)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    rows = []
    selected = [(tag, path, sha) for tag, path, sha in inputs() if tag in args.cases]
    assert len(selected) == len(args.cases)
    for tag, path, sha in selected:
        assert digest(path) == sha
        experiment(args, tag, path, rows)
