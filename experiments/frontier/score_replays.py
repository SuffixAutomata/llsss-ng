"""Check the archived replay tables and score observable predictors."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from pathlib import Path


def read(folder, name, sample):
    with (folder/(name+'.csv')).open() as stream:
        for r in csv.DictReader(stream):
            if r['sample'] == sample:
                yield {k: int(v) if v.isdecimal() else v for k, v in r.items()}


def sum_column(rows, column):
    return sum(r[column] for r in rows)


def share(rows, key, target):
    """Work in the top 10% by key. Give cutoff ties their fractional weight."""
    n = 0.1*len(rows)
    cutoff = sorted((r[key] for r in rows), reverse=True)[int(n)]
    higher = [r for r in rows if r[key] > cutoff]
    tied = [r for r in rows if r[key] == cutoff]
    score = sum_column(higher, target) + (n-len(higher))*sum_column(tied, target)/len(tied)
    return 100*score/sum_column(rows, target)


def score_joins(folder, sample):
    """Check the input and the eventual disposition of each part in each arm."""
    parts = {r['index']: r for r in read(folder, 'odd25-inputs', sample)}
    modes = ('auto', 'scaled', 0, 16)
    seen = set()
    times = defaultdict(float)
    counts = {}
    totals = Counter()
    for r in read(folder, 'odd25-joins', sample):
        i, mode, rep = r['index'], r['mode'], r['rep']
        assert r['input'] == parts[i]['records'] and r['cut'] == parts[i]['cut']
        assert (i, mode, rep) not in seen
        seen.add((i, mode, rep))
        if r['reason'] == 'exhausted':
            assert r['out'] == 0 and not r['next_reason']
        else:
            assert r['reason'] == 'row_limit' and r['out'] > 0
            assert r['next_reason'] == 'exhausted' and r['next_out'] == 0
        work = {k: v for k, v in r.items() if k != 'rep' and not k.endswith('seconds')}
        assert counts.setdefault((i, mode), work) == work
        for stage in ('', 'next_'):
            times[mode, stage] += float(r[stage+'seconds'] or 0)
            totals[mode, stage] += r[stage+'trials'] or 0
    assert parts and seen == {(i, m, rep) for i in parts for m in modes for rep in (1, 2)}
    print(sample, len(parts), 'parts,', sum_column(parts.values(), 'records'), 'records')
    for mode in modes:
        a, b = times[mode, '']/2, times[mode, 'next_']/2
        trials = (totals[mode, ''] + totals[mode, 'next_'])//2
        print(f'  {str(mode):8} {trials} trials, {a:.3f} + {b:.3f} = {a+b:.3f} s')


def score_rules(folder, table='rules'):
    times = Counter()
    trials = Counter()
    final = Counter()
    counts = {}
    visits = set()
    with (folder/(table+'.csv')).open() as stream:
        for r in csv.DictReader(stream):
            key = r['rule'], r['mode']
            visit = (*key, int(r['rep']))
            assert visit not in visits
            visits.add(visit)
            work = {k: v for k, v in r.items() if k != 'rep' and not k.endswith('seconds')}
            assert counts.setdefault(key, work) == work
            for k in ('missing', 'extra', 'missing_state', 'extra_state'):
                assert int(r[k]) == 0
            for stage in ('', 'next_'):
                times[key] += float(r[stage+'seconds'] or 0)/2
                trials[r['mode']] += int(r[stage+'trials'] or 0)/2
            final[r['mode']] += int(r['next_out'] or 0)/2
    rules = {k[0] for k in counts}
    modes = {k[1] for k in counts}
    assert len(rules) == 32 and 'auto' in modes
    assert visits == {(rule, m, n) for rule in rules for m in modes for n in (1, 2)}
    for mode in sorted(modes):
        total = sum(times[r, mode] for r in rules)
        faster = sum(times[r, mode] < times[r, 'auto'] for r in rules)
        print(f'{mode:8} {total:.3f} s, {int(trials[mode])} trials, '
              f'{int(final[mode])} records, faster than auto in {faster} of {len(rules)}')


def score(folder, sample):
    families = {}
    for table in ('families', 'consistency', 'queries'):
        seen = set()
        for row in read(folder, table, sample):
            key = row['part'], row['record']
            assert key not in seen
            seen.add(key)
            parent = families.setdefault(key, dict(future=0, size=0))
            assert all(parent[k] == row[k] for k in row.keys() & parent.keys())
            parent.update(row)
        assert seen == families.keys()
    children = list(read(folder, 'next', sample))
    for child in children:
        parent = families[child['part'], child['parent']]
        assert child['family'] == parent['d8p16_count']
        assert child['family_probes'] == parent['trials']
        parent['size'] += 1
        parent['future'] += child['choices']
    rows = list(families.values())
    for row in rows:
        assert row['size'] == row['probed_exact'] == row['d8p16_count']
        assert row['band'] == row['band_allowed']
        assert row['projected'] == row['d8p0_count']
        assert row['band'] >= row['triple'] >= row['exact'] >= row['projected_exact']
        assert row['projected'] >= row['projected_triple'] >= row['projected_exact']
        assert row['trials'] >= row['saved_exact'] >= row['saved_triple']
        assert row['v_parent'] == row['q_parent'] == 0
    print(sample, len(rows), 'families,', len(children), 'surviving records')

    for mode in ('projected', 'chronological', 'irregular', 'cycle', 'full', 'carry'):
        arms = [r for r in read(folder, 'decisions', sample) if r['mode'] == mode]
        assert sum_column(arms, 'input') == 2*len(rows)
        for k in ('missing', 'extra', 'missing_state', 'extra_state'):
            assert not sum_column(arms, k)
        if mode == 'full':
            for k in ('choices', 'probes', 'generated', 'out', 'capped'):
                assert sum_column(arms, k) == 2*sum_column(rows, k)
        if mode == 'projected':
            assert sum_column(arms, 'out') == 2*sum_column(rows, 'd16p16_count')
        seconds = sum(float(r['seconds'])+float(r['next_seconds']) for r in arms)/2
        print(f'  {mode:14} {seconds:.3f} s,', sum_column(arms, 'next_out')//2, 'outputs')
    print('  Projected, rejected, probe trials, removable trials')
    print(' ', sum_column(rows, 'projected'),
          sum_column(rows, 'projected')-sum_column(rows, 'projected_exact'),
          sum_column(rows, 'trials'), sum_column(rows, 'saved_exact'))
    for population, target, keys in [
        (rows, 'future', ['next_rows', 'd8p0_count', 'size', 'trials', 'future']),
        (children, 'choices', ['next_rows', 'remaining', 'all_rows', 'family', 'own_probe', 'choices'])
    ]:
        print('  Share of subsequent trials in the top tenth of',
              'families' if population is rows else 'individual records')
        for k in keys:
            print(f'    {k:16} {share(population, k, target):5.2f}%')

    times = Counter()
    for row in read(folder, 'implementations', sample):
        assert not row['missing'] and not row['extra']
        key = row['group'], row['mode'], row['build']
        times[key] += float(row['seconds'])/2
    for (group, mode, name), seconds in sorted(times.items()):
        print(f'  {group:8} {mode:10} {name:10} {seconds:.4f} s')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('folder', nargs='?', type=Path,
                        default=Path(__file__).parent/'search-results/engine/replay')
    args = parser.parse_args()
    for sample in 'ABC':
        score(args.folder, sample)
    for sample in ('h20', 'h28', 'donated', 'h46'):
        score_joins(args.folder, sample)
    score_rules(args.folder)
