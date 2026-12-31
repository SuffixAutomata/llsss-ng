"""Hit an actual resident-memory limit mid-round on A, then split and finish the saved work."""
import argparse
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from cold import compare
from late import baseline, queue
from measure import read, run, write


def check(binary, reference, dest, mib):
    dest.mkdir(parents=True, exist_ok=False)
    seed = reference/'seeds/A.frontier'

    def solve(name, source, goal=1922, storage='plain', policy='off', memory='1GiB'):
        return run(binary, dest/name, ['llsss', '--load', source, '--threads', 4, '--phase-progress',
                   '--phase-timings', '--frontier-pass', policy, '--frontier-storage', storage,
                   '--frontier-until', goal, '--max-memory', memory, '--save', 'pause',
                   '--partials', 'none', '--savedir', 'saves', '--partial-output', 'ship.rle'])

    stop = solve('stop', seed, policy='grid', memory=f'{mib}MiB')
    levels = stop['frontier_levels']
    print(stop['reason'], levels, flush=True)
    assert stop['reason'] == 'memory_cap' and stop['max_rss_bytes'] >= stop['memory_cap_bytes']
    assert stop['frontier_goal'] == 1922 and '1898' not in levels and levels.get('1922')
    pending = stop['frontier_count']-levels['1922']
    assert pending and stop['ranges'] and stop['pass_jobs'] == 1
    parent = Path(stop['checkpoint'])
    packed = solve('pack', parent, 1, 'zstd')
    assert packed['frontier_levels'] == levels and packed['frontier_goal'] == 1922
    restored = solve('unpack', packed['checkpoint'], 1)
    compare(parent, [Path(restored['checkpoint'])])
    folder = dest/'split'
    run(binary, folder, ['partition', '--load', packed['checkpoint'], '--parts', 3, '--materialize',
                         '--output', 'parts', '--', '--status-output', '{name}.json',
                         '--partial-output', '{name}.rle'], status=None)
    children = [Path(json.loads(p.read_text())['checkpoint']) for p in sorted(folder.glob('save-*.json'))]
    assert len(children) == 3
    compare(Path(packed['checkpoint']), children)

    results = [stop]
    actual = {}
    for i, child in enumerate(children):
        data = solve(f'finish-{i}', child)
        results.append(data)
        if data['reason'] == 'exhausted':
            continue
        assert data['reason'] == 'row_limit' and data['frontier_height'] == 1922
        part = queue('A', data['checkpoint'])
        assert len(part) == data['frontier_count'] and actual.keys().isdisjoint(part)
        actual.update(part)
    assert actual == queue('A', read(reference/'A-off')['checkpoint'])
    stats = {key: sum(r[key] for r in results) for key in ('choices', 'probes', 'rejected', 'capped')}
    assert stats['rejected']+len(actual) == baseline['A'][1]
    whole = read(reference/'A-grid')
    assert all(stats[key] == whole[key] for key in stats)
    row = dict(limit=stop['memory_cap_bytes'], peak=stop['max_rss_bytes'], pending=pending,
               finished=levels['1922'], donated=stop['donated'], ranges=stop['ranges'],
               kept=len(actual), **stats)
    print(row, flush=True)
    write(dest/'spill.csv', [row])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('reference', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--mib', type=int, default=30)
    args = parser.parse_args()
    check(args.binary.resolve(), args.reference.resolve(), args.out.resolve(), args.mib)
