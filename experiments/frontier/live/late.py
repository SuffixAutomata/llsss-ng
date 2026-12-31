"""Search the two complete 24+40 jobs, then check histories, domains and trial receipts."""
import argparse
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from measure import run, read, write
from seeds import create, here, seeds, records

baseline = {'A': (142723121, 2993096, 119515058, 30632, 329),
            'B': (109183958, 3506360, 78441614, 15216, 162)}


def search(args, name, mode):
    root = args.out.resolve()
    seed = root/'seeds'/f'{name}.frontier'
    if not seed.exists():
        create(args.binary, root/'seeds')
    result = run(args.binary, root/f'{name}-{mode}',
                 ['llsss', '--load', seed, '--threads', 1, '--phase-progress', '--phase-timings',
                  '--frontier-pass', mode, '--frontier-turn', args.turn, '--frontier-points', args.points,
                  '--save', 'pause', '--frontier-until', 1922])
    print(name, mode, result['wall'], result['choices'], result.get('pass_hits', 0), flush=True)


def queue(name, checkpoint):
    seed = tuple(map(int, (here/f'{name}.rows').read_text().split()))
    entries = {}
    for path, bound, lists in records(Path(checkpoint)):
        assert len(path) == 1922 and path[:1898] == seed
        key = path[1898:]
        assert key not in entries
        entries[key] = bound, lists
    return entries


def check(args):
    rows = []
    for name in args.families:
        choices, trials, probes, kept, caps = baseline[name]
        expected = None
        for mode in args.modes:
            root = args.out/f'{name}-{mode}'
            data = read(root)
            command = json.loads((root/'args.json').read_text())
            for key, value in [('pass', mode), ('points', args.points), ('turn', args.turn)]:
                assert command[command.index('--frontier-'+key)+1] == str(value)
            assert data['reason'] == 'row_limit' and data['frontier_height'] == 1922
            assert data['frontier_count'] == kept and data['capped'] == caps
            if mode == 'off':
                assert data['choices'] == choices and data['probes'] == probes
            else:
                assert data['pass_jobs'] == 1
                assert data['pass_choices'] <= args.points*8 + data['pass_turns']*args.turn
                assert data['pass_hits'] <= data['pass_turns'] <= args.points
            assert data['layer_generated'] == trials+data.get('pass_retries', 0)
            q = queue(name, data['checkpoint'])
            assert len(q) == kept
            if expected is None:
                expected = q
            assert q == expected, (name, mode)
            fields = ('wall user system max_rss_bytes choices probes capped layer_generated frontier_count '
                      'pass_priced pass_scoring_ns pass_elapsed_ns pass_turns pass_choices pass_probes pass_trials pass_hits '
                      'pass_cursors pass_retries')
            rows.append(dict(family=name, mode=mode, points=args.points, turn=args.turn,
                             **{k: data.get(k, 0) for k in fields.split()}))
    write(args.out/'late.csv', rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--families', nargs='+', choices=seeds, default=list(seeds))
    parser.add_argument('--modes', nargs='+', choices=['off', 'cutoff', 'grid'], default=['off', 'cutoff', 'grid'])
    parser.add_argument('--points', type=int, default=1024)
    parser.add_argument('--turn', type=int, default=8192)
    parser.add_argument('--action', choices=['search', 'check', 'both'], default='both')
    args = parser.parse_args()
    if args.action != 'check':
        for name in args.families:
            for mode in args.modes:
                search(args, name, mode)
    if args.action != 'search':
        check(args)


if __name__ == '__main__':
    main()
