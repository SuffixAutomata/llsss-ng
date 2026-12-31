"""Inject SIGINT in live workers. Repartition and drain every owner to the same cut."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from cold import blocks, compare
from measure import run, write
from seeds import records


def collect(result, goal):
    if result['reason'] == 'exhausted':
        return Counter()
    assert result['reason'] == 'row_limit' and result['frontier_height'] == goal
    rows = Counter(records(Path(result['checkpoint']), free_bits=8, domain_count=5))
    assert len(rows) == result['frontier_count'] and max(rows.values()) == 1
    return rows


def fingerprint(rows):
    digest = hashlib.sha256()
    for row in sorted(rows):
        digest.update(json.dumps(row, separators=(',', ':')).encode('ascii') + b'\n')
    return digest.hexdigest()


def compatibility(dest, binary, parent, expected, original, portable):
    # Keep the intermediate first-list owners and the unopened records
    # at their original depths when transferring to a plain-only solver.
    def reopen(name, reader, source, goal, *extra, code=0):
        return run(reader, dest/name, ['llsss', '--load', source, '--threads', 1, '--partials', 'none',
                   '--frontier-until', goal, '--save', 'pause', '--savedir', 'saves', *extra],
                   status=None if code else 'status.json', code=code)

    plain = reopen('plain', binary, parent, 1, '--frontier-storage', 'plain')['checkpoint']
    for name, reader in [('portable', portable), ('original', original)]:
        if reader:
            reopen(name+'-compressed', reader, parent, 1, code=2)
            assert collect(reopen(name, reader, plain, 42), 42) == expected
    if original:
        selective = reopen('selective', binary, plain, 1, '--frontier-pairs', 'selective')['checkpoint']
        reopen('unknown-pairs', original, selective, 1, code=2)
        info = reopen('override', original, selective, 42, '--frontier-pairs', 'auto')
        assert collect(info, 42) == expected


def main(binary, dest, original, portable):
    dest.mkdir(parents=True, exist_ok=False)

    def solver(name, args, *, threads=1, stop='', nth=1):
        execution = ['llsss', *args, '--threads', threads, '--partials', 'none',
                     '--phase-timings', '--phase-progress', '--save', 'pause',
                     '--partial-output', 'result.rle', '--savedir', 'saves']
        return run(binary, dest/name, execution, code=130 if stop else 0,
                   env={'RLIFE_STOP_AT': stop, 'RLIFE_STOP_N': str(nth)})

    # Use one thread to keep the ordinal and members of the fourth block stable.
    source = solver('seed', ['--adaptive-returns=frontier', '--rule', 'B36/S245', '--symmetry', 'even',
                             '3c8-w16', '--frontier-order', 'chronological', '--frontier-step', 16,
                             '--frontier-lookahead', 16, '--frontier-cache', 0, '--frontier-until', 26,
                             '--frontier-storage', 'zstd'])
    assert source['frontier_levels'] == {'26': 4894}
    seed = Path(source['checkpoint'])
    def use(goal, owner=seed):
        return ['--load', owner, '--frontier-until', goal, '--frontier-lookahead', 0 if goal == 27 else 16]
    turn = ['--frontier-pass', 'grid', '--frontier-turn', 31, '--frontier-min-product', 1,
            '--frontier-points', 64]
    plain = ['--frontier-storage', 'plain']
    rebuild = ['--frontier-rebuild', 'intersect']
    controls = {(goal, active): collect(solver(f'control-{goal}-{active}',
                [*use(goal), *(rebuild if active else []), *plain]), goal)
                for goal in (27, 42) for active in (False, True)}
    # Reconstruction changes the short horizon. A restart silently
    # dropping this request could pass the longer test on its own.
    assert len(controls[27, False]) == 9270 and len(controls[27, True]) == 9230
    assert len(controls[42, False]) == 8862
    # Starting with this one block leaves a worker waiting for ranges.
    # It contains a record that alone needs over 100,000 choices.
    single = dest/'single'
    run(binary, single, ['partition', '--load', seed, '--materialize', '--parts', source['partition_units'],
                         '--part', 4, '--output', 'parts', '--', '--status-output', 'picked.json',
                         '--partial-output', 'picked.rle'], status=None)
    owner = Path(json.loads((single/'picked.json').read_text())['checkpoint'])
    subset = collect(solver('control-single', [*use(42, owner), *plain]), 42)
    assert len(subset) == 477 and subset <= controls[42, False]
    # A resident cap must leave the whole input, even before any replay.
    stopped = solver('memory', [*use(42), *turn, *rebuild, '--max-memory', 1])
    assert stopped['reason'] == 'memory_cap' and stopped['choices'] == source['choices']
    compare(seed, [Path(stopped['checkpoint'])])

    rows = []
    for point, occurrence, goal in [('before', 1, 27), ('before', 2001, 27), ('replay', 1800, 27),
                                    ('after', 2001, 27), ('replay', 1800, 42), ('after', 2001, 42),
                                    ('cursor', 50, 42), ('donation', 1, 42), ('range', 1, 42)]:
        name = f'{point}-{occurrence}-{goal}'
        activation = point in ('before', 'replay', 'after')
        extra = rebuild if activation else []
        sharing = point in ('donation', 'range')
        result = solver(name, [*use(goal, owner if point == 'range' else seed), *extra, *turn],
                        threads=2 if sharing else 1, stop='donation' if sharing else point, nth=occurrence)
        assert result['exit_status'] == 130 and result['checkpoint']
        levels = result['frontier_levels']
        if sharing:
            assert result['donated'] and any(26 < int(h) < goal for h in levels), result
            if point == 'range':
                assert result['ranges'] and result['pass_retries'] and result['pass_hits']
                assert result['forwarded'] == levels.get('26') and result['forwarded'] > 0
        elif occurrence > 1:
            assert levels.get('26') and levels.get(str(goal)), result
        else:
            assert levels == source['frontier_levels']
        parent = Path(result['checkpoint'])
        # Check *all* frame bytes, including argument ownership, before
        # decoding anything. Then test that --part emits the same subset.
        children = []
        for mode, part in [('all', []), ('one', ['--part', 2])]:
            folder = dest/name/mode
            run(binary, folder, ['partition', '--load', parent, '--materialize', '--parts', 3, *part,
                                 '--output', 'parts', '--', '--status-output', '{name}.json',
                                 '--partial-output', '{name}.rle'], status=None)
            parts = [json.loads(path.read_text()) for path in sorted(folder.glob('save-*.json'))]
            paths = [Path(p['checkpoint']) for p in parts]
            if part:
                assert len(paths) == 1 and list(blocks(paths[0])) == list(blocks(children[1]))
            else:
                assert len(parts) == 3 and sum(p['frontier_count'] for p in parts) == result['frontier_count']
                compare(parent, paths)
                children = paths
        # The priority cursor must be gone at a block boundary. Turn the
        # pass off on purpose. Child counters start at zero on partition.
        got = Counter()
        for i, child in enumerate(children):
            info = solver(f'{name}/finish-{i}', ['--load', child, '--frontier-until', goal, *extra, *plain])
            got.update(collect(info, goal))
        assert got == (subset if point == 'range' else controls[goal, activation]), name
        if point == 'range' and (original or portable):
            compatibility(dest/name/'readers', binary, parent, subset, original, portable)
        row = dict(point=point, occurrence=occurrence, cut=goal, rebuilt=result.get('build_jobs', 0),
                   donated=result['donated'], ranges=result['ranges'], forwarded=result['forwarded'],
                   start=levels.get('26', 0),
                   between=sum(n for h, n in levels.items() if 26 < int(h) < goal),
                   goal=levels.get(str(goal), 0), owners=len(got), sha256=fingerprint(got))
        print(*row.values(), flush=True)
        rows.append(row)
        write(dest/'interrupt.csv', rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--original', type=Path, help='pre-change reader for plain restart compatibility')
    parser.add_argument('--portable', type=Path, help='current reader compiled without Zstandard')
    args = parser.parse_args()
    main(args.binary.resolve(), args.out.resolve(), args.original, args.portable)
