"""Audit all trials and price early confirmations from a diagnostic 24+40 run."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
from late import baseline
from measure import read, write
from seeds import here, seeds
from queue_stats import trajectory

dtype = np.dtype([('generation', '<u8'), ('probes', '<u8'), ('priced', '<u8'), ('scoring_ns', '<u8'),
                  ('path', '<u2', 24),
                  ('cost', '<u4'), ('event', 'u1'), ('priority', 'u1'), ('padding', '<u2')])
old_dtype = np.dtype([('path', '<u2', 24), ('cost', '<u2'), ('alive', 'u1'), ('capped', 'u1')])
REJECT, HIT, CAP, RETRY, PREFIX, BEGIN = range(6)


def inspect(root, family, mode):
    info = read(root/f'{family}-{mode}')
    file = root/f'{family}-{mode}'/'trials.bin'
    assert file.stat().st_size % dtype.itemsize == 0
    a = np.memmap(file, dtype=dtype, mode='r')
    assert (a['event'] <= BEGIN).all() and not a['padding'].any()
    for key in ('generation', 'priced', 'scoring_ns'):
        assert np.all(a[key][1:] >= a[key][:-1])
    for key in ('priced', 'scoring_ns'):
        assert a[key][-1] == info.get('pass_'+key, 0)
    assert info.get('pass_elapsed_ns', 0) >= a['scoring_ns'][-1]
    assert np.array_equal(a['probes'], a['cost'].cumsum())
    assert a['generation'][-1] <= info['choices']-info['probes']
    assert a['probes'][-1] == info['probes']
    assert (a['cost'] <= 8192).all() and (a['cost'][a['event'] == CAP] == 8192).all()
    assert np.all(a['priority'][1:] <= a['priority'][:-1])
    early = a[:int(a['priority'].sum())]
    event = early['event']
    assert np.count_nonzero(event == PREFIX) == info.get('pass_turns', 0)
    assert np.count_nonzero(event == HIT) == info.get('pass_hits', 0)
    assert np.count_nonzero(event == RETRY) == info.get('pass_retries', 0)
    assert np.count_nonzero(event < PREFIX) == info.get('pass_trials', 0)
    assert early['cost'].sum() == info.get('pass_probes', 0)
    assert np.count_nonzero(a['event'] == RETRY) == info.get('pass_retries', 0)
    if len(early):
        command = json.loads((file.parent/'args.json').read_text())
        turn = int(command[command.index('--frontier-turn')+1])
        points = int(command[command.index('--frontier-points')+1])
        starts = np.flatnonzero(event == BEGIN)
        finishes = np.flatnonzero(event == PREFIX)
        assert len(starts) == len(finishes) <= points and starts[0] == 0
        assert (starts < finishes).all() and np.array_equal(starts[1:], finishes[:-1]+1)
        assert np.array_equal(early['path'][starts], early['path'][finishes])
        work = early['generation']+early['probes']
        costs = work[finishes]-work[starts]
        assert (costs <= turn).all()
        assert 0 <= info['pass_choices']-int(costs.sum()) <= 8*points
        assert (costs[event[finishes-1] == RETRY] == turn).all()
        assert int(early['generation'][-1]+early['probes'][-1]) <= info['pass_choices']
        assert early['event'][-1] == PREFIX
        # A hit or unfinished probe ends the turn. Prefix events include
        # empty groups, so each charged attempt has an identifiable owner.
        ends = np.flatnonzero((event == HIT) | (event == RETRY))
        assert (event[ends+1] == PREFIX).all()
        assert np.array_equal(early['path'][ends, :8], early['path'][ends+1, :8])
    return a


def key(paths):
    # Big endian comparisons give lexical row order even above 255.
    return np.ascontiguousarray(paths, dtype='>u2').view('S48').ravel()


def reconcile(base, trace):
    # All committed trials belong to exactly one of two lexical streams.
    # Restore the first stream at its actual ordinal, never by a hash.
    done = trace[trace['event'] <= CAP]
    assert len(done) == len(base)
    n = int(done['priority'].sum())
    first, rest = done[:n], done[n:]
    keys = key(base['path'])
    where = np.searchsorted(keys, key(first['path']))
    assert np.all(where[1:] > where[:-1])
    late = np.ones(len(done), dtype=bool)
    late[where] = False
    for field in ['path', 'event', 'cost']:
        assert np.array_equal(first[field], base[field][where]), field
        assert np.array_equal(rest[field], base[field][late]), field
    retry = trace[trace['event'] == RETRY]
    at = np.searchsorted(keys, key(retry['path']))
    assert late[at].all() and np.array_equal(retry['path'], base['path'][at])
    assert (retry['cost'] < base['cost'][at]).all()


def concentration(family, mode, a, label, budget, ref):
    work = a['generation']+a['probes']
    visible = a[:np.searchsorted(work, budget, side='right')]
    hits = visible[visible['event'] == HIT]
    ref_rank = np.flatnonzero((hits['path'] == ref).all(axis=1))
    for h in [4, 8, 12, 16, 20, 24]:
        groups = Counter(map(tuple, hits['path'][:, :h]))
        peak = max(groups.values(), default=0)
        squares = sum(x*x for x in groups.values())
        yield dict(family=family, mode=mode, limit=label, choices=budget,
                   trials=np.count_nonzero(visible['event'] < PREFIX),
                   hit_count=len(hits), caps=np.count_nonzero(visible['event'] == CAP),
                   h=h, productive=len(groups), peak=peak, squares=squares,
                   effective=round(len(hits)**2/squares, 5) if squares else 0,
                   ref_group=groups[tuple(ref[:h])] if family == 'A' else 0,
                   ref_hit_rank=int(ref_rank[0])+1 if len(ref_rank) else 0)


def milestones(family, mode, a, ref):
    # Include the exact recorded ship once, even if it is late in the
    # drain. Pricing is charged at node entry, before any row is chosen.
    hits = a[a['event'] == HIT]
    wanted = [(str(i), i) for i in (1, 10, 20, 40, 48, 100, 1000)]
    if family == 'A':
        position, = np.flatnonzero((hits['path'] == ref).all(axis=1))
        wanted.append(('ship', int(position)+1))
    for label, i in wanted:
        item = hits[i-1]
        prefix = item['path'][:8]
        family_hits = np.all(hits['path'][:, :8] == prefix, axis=1)
        yield dict(family=family, mode=mode, milestone=label, rank=i, priority=item['priority'],
                   generation=item['generation'], probes=item['probes'], priced=item['priced'],
                   scoring_ns=item['scoring_ns'], families=len(set(map(tuple, hits['path'][:i, :8]))),
                   prefix=' '.join(map(str, prefix)), within=int(family_hits[:i].sum()),
                   group_total=int(family_hits.sum()))


def families(base):
    # All the control trials of one eight-row family are contiguous.
    prefix = base['path'][:, :8]
    split = np.flatnonzero(np.any(prefix[1:] != prefix[:-1], axis=1))+1
    return {tuple(prefix[i]): base[i:j] for i, j in zip(np.r_[0, split], np.r_[split, len(base)])}


def compare_turn(job, owned):
    # A turn must begin at the first ordinary trial of this family, even
    # when the last attempted probe must be retried in the drain.
    assert np.array_equal(job['path'], owned['path'][:len(job)])
    hits = np.flatnonzero(owned['event'] == HIT)
    until = hits[0]+1 if len(hits) else len(owned)
    assert len(job) <= until
    if np.any(job['event'] == HIT):
        assert len(hits) and len(job) == until
    return dict(full_trials=len(owned), full_hits=len(hits), full_caps=np.count_nonzero(owned['event'] == CAP),
                full_probes=owned['cost'].sum(), probes_to_first=owned['cost'][:until].sum())


def analyze(root, archive):
    rows, turns, progress = [], [], []
    ship = trajectory(here.parent/'ships/b36s245-3c8-w20even-span2120.rle')[-1]
    ref = ship[1898:1922]
    assert tuple(ship[:1898]) == tuple(map(int, (here/'A.rows').read_text().split()))
    for family, tag in seeds.items():
        choices, trials, probes, kept, caps = baseline[family]
        control = inspect(root, family, 'off')
        base = control[control['event'] != PREFIX]
        assert len(base) == trials and base['probes'][-1] == probes
        keys = key(base['path'])
        assert np.all(keys[1:] > keys[:-1])
        assert np.count_nonzero(base['event'] == CAP) == caps
        assert np.count_nonzero(base['event'] == HIT) == kept-caps
        groups = families(base)
        if archive:
            original = np.memmap(archive/f'check-{tag}.trials', dtype=old_dtype, mode='r')
            for field in ['path', 'cost']:
                assert np.array_equal(original[field], base[field])
            assert np.array_equal(original['alive']+original['capped'], base['event'])
        if family == 'A':
            assert list(base['path'][817249]) == ref and base['event'][817249] == HIT
        budgets = {mode: read(root/f'{family}-{mode}')['pass_choices'] for mode in ('grid', 'cutoff')}
        for mode in ['off', 'cutoff', 'grid']:
            a = control if mode == 'off' else inspect(root, family, mode)
            if mode != 'off':
                reconcile(base, a)
            progress.extend(milestones(family, mode, a, ref))
            for label, budget in [*budgets.items(), ('total', read(root/f'{family}-{mode}')['choices'])]:
                rows.extend(concentration(family, mode, a, label, budget, ref))
            early = a[:int(a['priority'].sum())]
            start = 0
            for i in np.flatnonzero(early['event'] == PREFIX):
                begin = early[start]
                job = early[start+1:i]
                end = early[i]
                assert begin['event'] == BEGIN
                assert (job['path'][:, :8] == end['path'][:8]).all()
                prefix = tuple(end['path'][:8])
                owned = groups.get(prefix, base[:0])
                turns.append(dict(family=family, mode=mode, prefix=' '.join(map(str, end['path'][:8])),
                                  trials=len(job), generation=end['generation']-begin['generation'],
                                  probes=job['cost'].sum(),
                                  hit=np.count_nonzero(job['event'] == HIT),
                                  retry=np.count_nonzero(job['event'] == RETRY),
                                  generation_to_end=end['generation'], probes_to_end=end['probes'],
                                  priced_to_end=end['priced'], **compare_turn(job, owned)))
                start = i+1
    write(root/'concentration.csv', rows)
    write(root/'turns.csv', turns)
    write(root/'milestones.csv', progress)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--archive', type=Path)
    args = parser.parse_args()
    analyze(args.root, args.archive)
