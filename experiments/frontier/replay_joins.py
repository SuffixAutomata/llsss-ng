"""Replay narrow odd-symmetry inputs with a common continuation after a cut.

The manifest identifies the exact saved blocks. Each first pass and
follow-up uses a separate solver process, one worker and no window cache.
Only the first pass varies the lower-row policy. With --through, compare
histories and complete saved states even when a probe hits its budget.
"""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from replay_policy import records, run


MANIFEST = Path(__file__).parent/'search-results/engine/replay/odd25-inputs.csv'
FIELDS = 'reason trials kept generated out peak bytes deepest probes rejected capped skipped seconds'.split()
DIFF = ['missing', 'extra', 'missing_state', 'extra_state']


def advance(args, root, start, cut, mode, tag, *, rule='B36/S245', width=25, probe=45, k=4, p=9):
    geometry = f'{k}c{p}-w{width}'
    initial = (['--load', start['checkpoint']] if start else
               ['--adaptive-returns=frontier', '--rule', rule, '--symmetry', 'odd', geometry])
    result, log = run(args, root, tag, [
        'llsss', *initial, '--frontier-until', str(cut),
        '--frontier-step', str(2*p), '--frontier-lookahead', str(probe), '--frontier-cache', '0',
        '--frontier-pairs', mode, '--frontier-order', 'projected', '--threads', '1',
        '--max-memory', '1GiB', '--save', 'pause', '--savedir', 'out', '--search-name', tag,
        '--checkpoint-seconds', '3600', '--phase-progress', '--phase-timings',
        '--partials', 'none', '--partial-output', 'unused.rle'])
    if not re.search(rf'geom={geometry} .*rule={re.escape(rule)} .*left_edge=odd ', log):
        raise ValueError(f'expected {k}c/{p} odd width {width} in {rule}')
    if result['reason'] not in ('row_limit', 'exhausted'):
        raise RuntimeError((tag, result))

    def stats(prefix):
        return [dict(re.findall(r'(\w+)=(\S+)', line)) for line in log.splitlines() if line.startswith(prefix)]

    layers = stats('frontier depth=')
    summary, = stats('frontier rounds=')
    if not start:
        start = dict(frontier_count=1, choices=0, kept=0)
    if layers:
        assert int(layers[0]['in']) == start['frontier_count']
    assert result['reason'] == 'exhausted' or int(layers[-1]['depth']) == cut
    trials = result['choices'] - start['choices']
    assert trials == sum(int(r['choices']) for r in layers)
    values = [result['reason'], trials, result['kept']-start['kept'],
              sum(int(r['generated']) for r in layers), result['frontier_count'],
              summary['peak'], layers[-1]['bytes'] if layers else 0, result['deepest_prefix'],
              summary['probes'], summary['rejected'], summary['capped'], summary['proved'],
              round(sum(float(r['seconds']) for r in layers), 9)]
    return result, values


def measure(args, row, rep, mode):
    path = args.inputs/row['file']
    if sha256(path.read_bytes()).hexdigest() != row['sha256']:
        raise ValueError(f'input does not match the manifest: {path}')
    seed = dict(checkpoint=str(path), frontier_count=int(row['records']), choices=0, kept=0)
    params = dict(rule=row.get('rule', 'B36/S245'), width=int(row.get('width', 25)),
                  k=int(row.get('k', 4)), p=int(row.get('p', 9)), probe=int(row.get('probe', 45)))
    states = Counter()
    with TemporaryDirectory() as folder:
        root = Path(folder)
        stage, first = advance(args, root, seed, int(row['cut']), mode, 'first', **params)
        second = ['']*len(FIELDS)
        if stage['frontier_count']:
            if args.through and args.through <= int(row['cut']):
                raise ValueError('the comparison cut must follow the first cut')
            end, second = advance(args, root, stage, args.through or 512, 'auto', 'follow', **params)
            if not args.through and not end['exhausted']:
                raise RuntimeError(f'unresolved work on {path} after 512 rows')
            if end['frontier_count']:
                states.update(records(Path(end['checkpoint']), free_bits=(params['width']+1)//2,
                                      domain_count=params['p']-params['k']))
                assert sum(states.values()) == end['frontier_count']
                assert all(len(path) == args.through for path, _, _ in states)
    return [row['sample'], row['index'], row['records'], row['cut'], rep, mode, *first, *second], states


def differences(baseline, current):
    paths = Counter(path for path, _, _ in baseline.elements())
    actual = Counter(path for path, _, _ in current.elements())
    return [sum((a-b).values()) for a, b in
            ((paths, actual), (actual, paths), (baseline, current), (current, baseline))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('inputs', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--manifest', type=Path, default=MANIFEST)
    parser.add_argument('--sample', nargs='+')
    parser.add_argument('--through', type=int, help='allow unfinished work at this common later cut')
    parser.add_argument('--mode', nargs='+', default=['auto', 'scaled', '0', '16'])
    parser.add_argument('--repeats', type=int, default=2)
    parser.add_argument('--timeout', type=int, default=300)
    args = parser.parse_args()
    if args.through and 'auto' not in args.mode:
        parser.error('include auto for comparisons at a fixed cut')
    args.binary, args.inputs = args.binary.resolve(), args.inputs.resolve()
    with args.manifest.open() as source, args.output.open('x') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['sample', 'index', 'input', 'cut', 'rep', 'mode',
                         *FIELDS, *['next_'+k for k in FIELDS], *(DIFF if args.through else [])])
        rows = list(csv.DictReader(source))
        if args.sample and set(args.sample) - {r['sample'] for r in rows}:
            raise ValueError('unrecognized sample in manifest')
        for row in rows:
            if args.sample and row['sample'] not in args.sample:
                continue
            for rep in range(1, args.repeats+1):
                modes = args.mode if (int(row['index'])+rep)%2 == 0 else args.mode[::-1]
                batch = [measure(args, row, rep, mode) for mode in modes]
                for values, states in batch:
                    if args.through:
                        values += differences(batch[modes.index('auto')][1], states)
                    writer.writerow(values)
                    out.flush()
                    print(*values, flush=True)
                del batch, states


if __name__ == '__main__':
    main()
