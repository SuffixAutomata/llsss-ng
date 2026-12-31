"""Price a 24+40 cut and its common chronological continuation, without trial logging."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from late import baseline
from measure import read, run, write
from seeds import create, here, records, seeds
from queue_stats import trajectory

modes = ['off', 'cutoff', 'grid', 'scaled', 'delayed', 'selective', 'projected']
fields = ('wall user system max_rss_bytes layer_choices layer_generated layer_bytes probes rejected capped '
          'frontier_count row_joins row_deferred row_reordered join_immediate join_delayed join_skipped '
          'build_jobs build_refuted build_removed build_rebuild_ns pass_jobs pass_priced pass_scoring_ns pass_elapsed_ns '
          'pass_turns pass_choices pass_probes pass_trials pass_hits pass_cursors pass_retries').split()


def arguments(seed, mode, cut):
    # Keep the same end of the probe at h=1962. The saved p-k lists
    # and bound survive a real checkpoint/reload between the two cuts.
    order = 'projected' if mode == 'projected' else 'chronological'
    pairs = mode if mode in ('scaled', 'delayed', 'selective') else '0'
    args = ['llsss', '--load', seed, '--threads', 1, '--phase-progress', '--phase-timings',
            '--frontier-order', order, '--frontier-pairs', pairs, '--frontier-cache', 0,
            '--frontier-step', 24 if cut == 1922 else cut-1922,
            '--frontier-lookahead', 1962-cut, '--frontier-until', cut, '--partials', 'none',
            '--partial-output', 'ship.rle', '--max-memory', '2GiB', '--save', 'pause', '--savedir', 'saves']
    if mode in ('grid', 'cutoff'):
        args.extend(['--frontier-pass', mode, '--frontier-points', 1024, '--frontier-turn', 8192])
    if mode == 'rebuild':
        args.extend(['--frontier-rebuild', 'intersect'])
    return args


def collect(family, cut, info, ship):
    parent = tuple(map(int, (here/f'{family}.rows').read_text().split()))
    states = {}
    for path, bound, lists in records(Path(info['checkpoint'])):
        assert path[:1898] == parent and len(path) == cut
        key = path[1898:]
        assert key not in states
        states[key] = bound, lists
    assert len(states) == info['frontier_count']
    if family == 'A':
        assert tuple(ship[1898:cut]) in states
    return states


def compare(states, expected):
    return dict(missing=len(expected.keys()-states), extra=len(states.keys()-expected),
                changed=sum(expected[key] != states[key] for key in expected.keys() & states.keys()))


def measure(args, folder, seed, mode, cut):
    cmd = arguments(seed, mode, cut)
    if args.action == 'check' or (args.action == 'resume' and folder.exists()):
        previous = json.loads((folder/'args.json').read_text())
        assert previous == [str(args.binary), *map(str, cmd), '--status-output', 'status.json']
        info = read(folder)
    else:
        info = run(args.binary, folder, cmd)
    assert info['reason'] == 'row_limit' and info['frontier_height'] == cut
    assert info['rounds'] == 1 and info['layer_depth'] == cut and info['layer_lookahead'] == 1962-cut
    assert info['layer_generated'] == info['frontier_count'] + info['rejected'] + info.get('pass_retries', 0)
    return info


def main(args):
    args.binary = args.binary.resolve()
    dest = args.out.resolve()
    dest.mkdir(parents=True, exist_ok=True)
    binary_id = hashlib.sha256(args.binary.read_bytes()).hexdigest()
    marker = dest/'binary.sha256'
    if marker.exists():
        assert marker.read_text().strip() == binary_id
    else:
        marker.write_text(binary_id+'\n')
    if not (dest/'seeds').exists():
        create(args.binary, dest/'seeds')
    ship = trajectory(here.parent/'ships/b36s245-3c8-w20even-span2120.rle')[-1]
    rows = []
    references = {}
    for rep in range(1, args.repeats+1):
        for family in args.families:
            i = list(seeds).index(family)
            q, trials, probes, kept, caps = baseline[family]
            offset = ((rep-1)*(len(args.modes)//args.repeats) + i*(len(args.modes)//2)) % len(args.modes)
            for mode in args.modes[offset:]+args.modes[:offset]:
                folder = dest/f'{family}-{rep}-{mode}'
                first = measure(args, folder/'first', dest/'seeds'/f'{family}.frontier', mode, 1922)
                if mode == 'off':
                    assert (first['choices'], first['layer_generated'], first['probes'],
                            first['frontier_count'], first['capped']) == (q, trials, probes, kept, caps)
                if mode in ('cutoff', 'grid'):
                    assert first['pass_jobs'] == 1 and first['layer_generated']-first['pass_retries'] == trials
                    assert first['pass_hits'] <= first['pass_turns'] <= 1024
                    assert first['pass_choices'] <= 8192 + first['pass_turns']*8192
                    assert first['capped'] == caps
                final_cut = 1922+args.follow
                follow = measure(args, folder/'follow', first['checkpoint'], 'off', final_cut)
                assert follow['choices'] == first['choices'] + follow['layer_choices']
                print(family, rep, mode, first['wall'], follow['wall'], first['frontier_count'],
                      follow['frontier_count'], flush=True)
                for cut, info in [(1922, first), (final_cut, follow)]:
                    rows.append(dict(family=family, rep=rep, mode=mode, cut=cut,
                                     **{k: info.get(k, 0) for k in fields}))
            # Decode every output *after* timing. Compare complete paths
            # without hashing and compare all lists and inclusive bounds
            # on common paths even if a different proof saved some work.
            for cut, stage in [(1922, 'first'), (1922+args.follow, 'follow')]:
                def state(rep, mode):
                    return collect(family, cut, read(dest/f'{family}-{rep}-{mode}'/stage), ship)
                if rep == 1:
                    references[family, cut] = state(1, 'off')
                for row in rows:
                    if row['family'] == family and row['rep'] == rep and row['cut'] == cut:
                        actual = state(rep, row['mode'])
                        row.update(compare(actual, references[family, cut]))
                        if row['mode'] in ('off', 'grid', 'cutoff'):
                            assert actual == references[family, cut]
            write(dest/'active.csv', rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--families', nargs='+', choices=seeds, default=list(seeds))
    parser.add_argument('--modes', nargs='+', choices=[*modes, 'rebuild'], default=modes)
    parser.add_argument('--follow', type=int, choices=range(1, 17), default=1)
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--action', choices=['run', 'resume', 'check'], default='run')
    args = parser.parse_args()
    if 'off' not in args.modes:
        parser.error('include off as the common reference')
    main(args)
