"""Check the small published measurements and evolve the returned ships again."""
import argparse
from collections import defaultdict
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from late import baseline
from costs import explorer, render
from measure import write
from resolve import trajectory, widen
from search import cases, modes, verify
from seeds import here, literal
from montage import recover
from rolling_oracle import shortest

suites = ('serial', 'parallel', 'scale', 'relief', 'forward')
tables = {'active': ['active'], 'resolve': ['resolve'], 'reference': ['late', 'concentration', 'turns', 'milestones'],
          'ranges': ['ranges'], 'recovery': ['interrupt'], 'spill': ['spill'], 'cold': ['cold'],
          'activation': ['activate'], 'reopened': ['reopened']}
archives = {'E20-h1874', 'O25-h28', 'O21-h330', 'L27-h24'}
plan = {
    'serial': (set(cases)-{'O120'}, {*modes, 'original'}, 3, 1),
    'parallel': (set(cases)-{'O120', 'C3', 'P63'}, {'off', 'control', 'cutoff', 'grid', 'selective'}, 3, 8),
    'scale': ({'O120'}, {'off', 'control', 'cutoff', 'grid', 'scaled', 'selective', 'delayed'}, 1, 8),
    'relief': ({'O120'}, {'off', 'control', 'cutoff', 'grid', 'scaled', 'selective', 'delayed', 'zstd'}, 1, 8),
    'forward': ({'O120'}, {'control', 'cutoff', 'grid', 'off', 'selective', 'selective-zstd', 'zstd'}, 1, 8),
}


def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def group(items, *fields):
    batches = defaultdict(list)
    for item in items:
        batches[tuple(item[k] for k in fields)].append(item)
    return batches


def number(item, *fields):
    return tuple(int(item[k]) for k in fields)


def collect(root, dest):
    # Copy only the compact tables and one RLE per distinct witness.
    # Never include a local path, a checkpoint or a trial tape.
    (dest/'ships').mkdir(parents=True, exist_ok=True)
    def lanes(name, manifest):
        if (root/name).is_dir():
            return [root/name]
        sources = sorted(p for p in root.glob(name+'-?') if p.is_dir())
        assert len({(p/manifest).read_bytes() for p in sources}) == 1
        return sources

    layers = []
    for suite in suites:
        combined = []
        for source in lanes(suite, 'binaries.json'):
            for row in rows(source/'search.csv'):
                combined.append(row)
                folder = source/f"{row['case']}-{row['rep']}-{row['mode']}"
                if row['case'] == 'O120' or (suite == 'parallel' and row['case'] == 'H160'):
                    for line in (folder/'log').read_text().splitlines():
                        if line.startswith('frontier depth='):
                            fields = dict(v.split('=', 1) for v in line.split()[1:])
                            layers.append({'suite': suite, 'case': row['case'], 'mode': row['mode'],
                                           'rep': row['rep'], **fields})
                key = row['witness']
                if key:
                    file = folder/'ship.rle'
                    assert key == hashlib.sha256(file.read_bytes()).hexdigest()
                    shutil.copyfile(file, dest/'ships'/f'{row["case"]}-{key[:12]}.rle')
        write(dest/(suite+'.csv'), combined)
    write(dest/'rounds.csv', layers)
    for folder, files in tables.items():
        for name in files:
            if name == 'active':
                write(dest/'active.csv', [r for p in lanes(folder, 'binary.sha256') for r in rows(p/'active.csv')])
            elif name == 'resolve':
                data = rows(root/folder/'resolve.csv')
                write(dest/'resolve.csv', [{**r, **extra} for r, extra in zip(data, extensions(data), strict=True)])
            else:
                shutil.copyfile(root/folder/(name+'.csv'), dest/(name+'.csv'))
    (dest/'costs.md').write_text('\n'.join(render(dest))+'\n')
    (dest/'explorer.html').write_text(explorer(dest))


def resources(item):
    assert float(item['wall']) > 0 and float(item['user']) >= 0 and float(item['system']) >= 0
    assert int(item.get('max_rss_bytes', item.get('peak_rss', 0))) > 0


def searches(dest):
    answers, ships = {}, set()
    phase_sets = {}
    large = {}
    total = confirmed = 0
    for suite in suites:
        data = rows(dest/(suite+'.csv'))
        names, variants, repeats, workers = plan[suite]
        expected = {(name, str(rep), mode) for name in names for rep in range(1, repeats+1)
                    for mode in variants if name != 'C3' or mode in ('off', 'projected', 'original')}
        assert len(data) == len(expected) and set(group(data, 'case', 'rep', 'mode')) == expected, suite
        for row in data:
            total += 1
            resources(row)
            assert int(row['workers']) == workers
            name, answer = row['case'], row['answer']
            case = cases[name]
            assert answers.setdefault(name, answer) == answer
            assert not case.expected or case.expected == answer
            assert (row['rule'], row['geometry'], row['edge']) == (case.rule, case.geometry, case.edge)
            assert int(row['bound']) == case.limit
            if row['mode'] in ('grid', 'cutoff', 'control'):
                jobs, turns, choices, hits = number(row, 'pass_jobs', 'pass_turns', 'pass_choices', 'pass_hits')
                assert hits <= turns <= jobs*1024 and choices <= 8192*(jobs+turns)
                assert int(row['pass_elapsed_ns']) >= int(row['pass_scoring_ns'])
                assert row['mode'] != 'control' or not jobs
                batches = 1 if suite == 'scale' else 8
                forwarding = suite not in ('scale', 'relief')
                assert int(row['pending_peak']) <= (128+batches*32*256+256*forwarding)*workers
                assert sum(number(row, 'ranges', 'forwarded')) <= int(row['donated'])
                if not forwarding or workers == 1:
                    assert not int(row['forwarded'])
                if suite == 'scale' or int(row['workers']) == 1:
                    assert not int(row['ranges'])
            if name == 'O120':
                # Same physical trial counts and the same priority work
                # across all schedulers with the cache disabled.
                invariants = number(row, 'rounds', 'peak', 'choices', 'probes', 'rejected', 'capped',
                                    'pass_jobs', 'pass_priced', 'pass_turns', 'pass_trials', 'pass_hits',
                                    'pass_retries', 'pass_choices', 'pass_probes', 'pass_cursors')
                equivalent = {'zstd': 'off', 'selective-zstd': 'selective'}.get(row['mode'], row['mode'])
                assert large.setdefault(equivalent, invariants) == invariants
            h, cells = number(row, 'height', 'cells')
            key = row['witness']
            if answer == 'completion':
                confirmed += 1
                assert h > 0 and (not case.limit or h <= case.limit)
                file = dest/'ships'/f'{name}-{key[:12]}.rle'
                assert hashlib.sha256(file.read_bytes()).hexdigest() == key
                text = file.read_text()
                assert text.splitlines()[0] == f'#C llsss completion height={h} geometry={case.geometry}'
                edge = case.edge if case.edge != 'asymmetric' else 'bg'
                width = case.width+4 if edge == 'bg' else case.width//2+3
                assert verify(text, case.rule, case.k, case.p, width, edge, False, h)[0] == cells
                if file not in ships:
                    phases = recover(text, case.rule, case.k, case.p, width, edge, False, h)
                    phase_sets[file] = (case.rule, case.k, case.p, tuple(map(frozenset, phases)))
                ships.add(file)
            else:
                assert answer == ('bounded' if case.limit else 'exhausted')
                assert not h and not cells and not key
        for (case, rep), batch in group(data, 'case', 'rep').items():
            policies = {r['mode']: r for r in batch}
            if suite == 'forward':
                assert int(policies['grid']['forwarded']) > 0
                for plain, packed in [('off', 'zstd'), ('selective', 'selective-zstd')]:
                    for field in ('kept', 'join_immediate', 'join_delayed', 'join_skipped'):
                        assert policies[plain][field] == policies[packed][field]
                    assert int(policies[packed]['peak_bytes']) < int(policies[plain]['peak_bytes'])
            assert 'off' in policies
            if case in ('C13', 'C11', 'C3') and suite == 'serial':
                assert int(policies['off']['row_loops']) > 0
            if case != 'C3':
                assert {'grid', 'cutoff'} <= policies.keys()
            if batch[0]['answer'] == 'bounded' or case == 'C11':
                # With the window cache off, strict priority must retain
                # every verdict, including every unresolved ordinary cap.
                for mode in ('cutoff', 'grid', 'control', 'original', 'zstd'):
                    if mode in policies:
                        for field in ('rounds', 'rejected', 'capped', 'peak'):
                            assert policies[mode][field] == policies['off'][field], (case, mode, field)
    assert set(answers) == set(cases)
    assert ships == set((dest/'ships').glob('*.rle'))
    print(f'{total} complete searches, {confirmed} returns, {len(ships)} verified RLE files, '
          f'{len(set(phase_sets.values()))} different sequences of physical phases')


def graphs():
    # Direct breadth traversal of literal 2p-row tuples, with its own
    # scalar local rule. Width includes the two forced right-hand zeros.
    for name, count in [('C3', 135394), ('C11', 1514602)]:
        c = cases[name]
        answer, _, states = shortest(c.rule, c.k, c.p, c.width//2+3, c.edge, 'bg')
        assert answer == c.expected == 'exhausted' and states == count
        print(f'{name} exhausted in the independent graph of {states} row windows')


def rounds(dest):
    layers = group(rows(dest/'rounds.csv'), 'suite', 'case', 'mode', 'rep')
    for suite in ('parallel', 'scale', 'relief', 'forward'):
        for record in rows(dest/(suite+'.csv')):
            if record['case'] not in ('H160', 'O120'):
                continue
            batch = layers.pop((suite, record['case'], record['mode'], record['rep']))
            assert len(batch) == int(record['rounds'])
            previous, total, depth = 1, 0, 0
            for row in batch:
                assert int(row['in']) == previous and int(row['depth']) > depth
                previous, depth = number(row, 'out', 'depth')
                total += int(row['choices'])
                assert total == int(row['total'])
                assert 0 < float(row['seconds']) <= float(row['elapsed'])
            assert not previous and total == int(record['choices'])
            for field in ('probes', 'donated', 'duplicates'):
                assert sum(int(r[field]) for r in batch) == int(record[field])
            assert max(int(r['out']) for r in batch) == int(record['peak'])
            assert max(int(r['bytes']) for r in batch) == int(record['peak_bytes'])
    assert not layers


def tapes(dest):
    late = {(r['family'], r['mode']): r for r in rows(dest/'late.csv')}
    progress = group(rows(dest/'milestones.csv'), 'family', 'mode')
    turns = group(rows(dest/'turns.csv'), 'family', 'mode')
    observed = group(rows(dest/'concentration.csv'), 'family', 'mode', 'limit')
    offline = here.parent/'search-results/representation'
    predicted = {(r['family'], r['method']): r for r in rows(offline/'prefix_costs.csv')
                 if (r['h'], r['policy'], r['b']) == ('8', 'count', '10')}
    bounds = {r['family']: r for r in rows(offline/'turns.csv')
              if (r['h'], r['policy'], r['b'], r['allocation'], r['allowance']) ==
              ('8', 'count', '10', 'prefix', '8192')}
    assert len(late) == 6 and len(progress) == 6 and len(turns) == 4 and len(observed) == 18
    for (family, mode), r in late.items():
        resources(r)
        q, trials, probes, kept, caps = baseline[family]
        n, hits, retries = number(r, 'pass_turns', 'pass_hits', 'pass_retries')
        assert int(r['layer_generated']) == trials+retries
        assert number(r, 'frontier_count', 'capped') == (kept, caps)
        if mode == 'off':
            assert number(r, 'choices', 'probes') == (q, probes)
        else:
            batch = turns[family, mode]
            assert n == len(batch) == len({t['prefix'] for t in batch})
            expected = predicted[family, 'fixed' if mode == 'grid' else 'cutoff']
            assert sum(int(t['full_trials']) > 0 for t in batch) == int(expected['prefixes'])
            assert sum(int(t['full_hits']) > 0 for t in batch) == int(expected['productive'])
            for raw, target in [('full_trials', 'trials'), ('full_hits', 'confirmed'), ('full_caps', 'caps'),
                                ('full_probes', 'probes'), ('probes_to_first', 'first')]:
                assert sum(int(t[raw]) for t in batch) == int(expected[target])
            if mode == 'grid':
                estimate = bounds[family]
                assert int(estimate['guaranteed']) <= hits <= int(estimate['possible'])
                assert int(estimate['low']) <= int(r['pass_choices']) <= int(estimate['high'])
            assert int(r['pass_priced']) >= int(expected['priced'])
            assert sum(int(t['hit']) for t in batch) == hits
            assert sum(int(t['retry']) for t in batch) == retries
            for a, b in [('trials', 'pass_trials'), ('probes', 'pass_probes')]:
                assert sum(int(t[a]) for t in batch) == int(r[b])
            upstream = int(r['pass_choices'])
            for t in batch:
                cost = sum(number(t, 'generation', 'probes'))
                assert cost <= int(r['turn']) and sum(number(t, 'hit', 'retry')) <= 1
                assert int(t['hit']) <= int(t['full_hits']) and int(t['trials']) <= int(t['full_trials'])
                assert int(t['probes']) <= int(t['probes_to_first']) <= int(t['full_probes'])
                if int(t['hit']):
                    assert t['probes'] == t['probes_to_first']
                elif int(t['full_hits']):
                    assert cost == int(r['turn'])
                if int(t['retry']):
                    assert cost == int(r['turn'])
                upstream -= cost
            assert 0 <= upstream <= 8*int(r['points'])
        for step in progress[family, mode]:
            assert int(step['priced']) <= int(r['pass_priced'])
            assert sum(number(step, 'generation', 'probes')) <= int(r['choices'])
            rank, within, size = number(step, 'rank', 'within', 'group_total')
            assert 1 <= within <= min(rank, size) and size <= kept-caps
            if step['milestone'] == 'ship':
                assert family == 'A' and int(step['priority']) == 0
                assert (within, size) == (7100, 24454)
                if mode != 'off':
                    turn, = [t for t in turns[family, mode] if t['prefix'] == step['prefix']]
                    assert int(turn['full_hits']) == size and not int(turn['hit'])
            else:
                assert rank == int(step['milestone'])
        for limit in ('cutoff', 'grid', 'total'):
            levels = observed[family, mode, limit]
            assert [int(l['h']) for l in levels] == [4, 8, 12, 16, 20, 24]
            budget = r['choices'] if limit == 'total' else late[family, limit]['pass_choices']
            for level in levels:
                assert level['choices'] == budget
                count, groups, peak, squares = number(level, 'hit_count', 'productive', 'peak', 'squares')
                assert 1 <= groups <= count and peak*peak <= squares <= count*peak
                assert abs(float(level['effective']) - count*count/squares) <= 0.000006
                if limit == 'total':
                    assert count == kept-caps and int(level['caps']) == caps
            if mode == limit:
                assert number(levels[1], 'hit_count', 'productive', 'peak') == (hits, hits, 1)
    print(f"{sum(x[1] for x in baseline.values())} control trials, {sum(map(len, turns.values()))} priced turns")


def cuts(dest):
    data = rows(dest/'active.csv')
    traced = {(r['family'], r['mode']): r for r in rows(dest/'late.csv')}
    groups = group(data, 'family', 'rep', 'mode')
    assert set(groups) == {(family, str(rep), mode) for family in baseline for rep in (1, 2, 3) for mode in modes}
    for (family, rep, mode), pair in groups.items():
        assert [int(row['cut']) for row in pair] == [1922, 1923]
        for row in pair:
            resources(row)
            assert int(row['layer_generated']) == sum(number(row, 'rejected', 'frontier_count', 'pass_retries'))
            if mode in ('grid', 'cutoff', 'off'):
                assert number(row, 'missing', 'extra', 'changed') == (0, 0, 0)
        if mode == 'off':
            assert number(pair[0], 'layer_choices', 'layer_generated', 'probes', 'frontier_count', 'capped') == baseline[family]
        if mode in ('cutoff', 'grid'):
            matched = traced[family, mode]
            for field in ('pass_priced', 'pass_turns', 'pass_trials', 'pass_hits', 'pass_probes', 'pass_choices',
                          'pass_cursors', 'pass_retries', 'layer_generated', 'probes', 'capped', 'frontier_count'):
                assert pair[0][field] == matched[field]
            assert pair[0]['layer_choices'] == matched['choices']
            assert int(pair[0]['pass_elapsed_ns']) >= int(pair[0]['pass_scoring_ns']) > 0
            assert not int(pair[1]['pass_jobs'])
        if mode == 'selective':
            assert sum(number(pair[0], 'join_immediate', 'join_delayed', 'join_skipped')) > 0
    for key, batch in group(data, 'family', 'mode', 'cut').items():
        assert len({number(r, 'layer_choices', 'probes', 'frontier_count', 'capped',
                           'missing', 'extra', 'changed') for r in batch}) == 1
    print(f'{len(data)//2} paired cut and chronological continuation runs')


def extensions(data):
    # Each line supplies only the sixteen rows before the cut. Compute
    # an independent lower witness and exhaust the next finite depth.
    windows = '\n'.join(' '.join(r['suffix'].split()[-16:]) for r in data) + '\n'
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp)/'extend'
        subprocess.run(['c++', '-O3', '-std=c++20', here/'extend.cpp', '-o', binary], check=True)
        result = subprocess.run([binary], input=windows, text=True, stdout=subprocess.PIPE, check=True)
    for line in result.stdout.splitlines():
        depth, visits, *tail = line.split()
        assert int(depth) == len(tail)
        yield dict(extension_rows=depth, refutation_visits=visits, witness=' '.join(tail))


def continuations(dest, *, compute=False):
    data = rows(dest/'resolve.csv')
    if compute:
        for row, extra in zip(data, extensions(data), strict=True):
            assert all(row[k] == v for k, v in extra.items())
    ship = tuple(trajectory(here.parent/'ships/b36s245-3c8-w20even-span2120.rle')[-1])
    queues = defaultdict(set)
    seen = set()
    for r in data:
        resources(r)
        family = r['family']
        path, domains = widen(family, tuple(map(int, r['suffix'].split())))
        assert tuple(map(int, r['domain_sizes'].split())) == tuple(map(len, domains))
        assert path not in seen
        seen.add(path)
        owners = r['owners'].split()
        assert owners == [m for m in modes if m in owners]
        assert 1 <= int(r['states']) <= len(owners)
        for mode in owners:
            queues[family, mode].add(path)
        assert (path == ship[:1923]) == (owners == modes) == int(r['control'])
        assert number(r, 'row_loops', 'duplicates') == (0, 0)
        tail = tuple(map(int, r['witness'].split()))
        assert len(tail) == int(r['extension_rows']) and all(0 <= v < 1024 for v in tail)
        extended = path+tail
        for i in range(len(path), len(extended)):
            assert literal(extended[i-16], extended[i-8], extended[i]) == extended[i-5]
        if int(r['control']):
            assert len(tail) == 57 and int(r['refutation_visits']) == 0
            assert r['reason'] == 'row_limit' and family == 'A'
            assert int(r['frontier_count']) > 0 and int(r['rounds']) == 16
        else:
            assert len(tail) < 57 and int(r['refutation_visits']) > 0
            assert r['reason'] == 'exhausted' and not int(r['frontier_count'])
            assert int(r['rounds']) in (1, 2)
    assert sum(int(r['control']) for r in data) == 1
    assert {k: len(v) for (k,), v in group(data, 'family').items()} == {'A': 41, 'B': 19}
    for row in rows(dest/'active.csv'):
        if row['cut'] == '1923':
            control = queues[row['family'], 'off']
            other = queues[row['family'], row['mode']]
            assert number(row, 'missing', 'extra') == (len(control-other), len(other-control))
    print(f'{len(data)-1} nonshared histories exhausted from widened lists, one ship control retained')
    if compute:
        visits = sum(int(r['refutation_visits']) for r in data)
        print(f'Independent finite refutations visited {visits} prefixes')


def ranges(dest):
    # The full membership audit requires the original active outputs.
    # Reconcile its aggregate counts with every measured cut here.
    active = group(rows(dest/'active.csv'), 'family', 'cut')
    summary = group(rows(dest/'ranges.csv'), 'family', 'cut')
    assert summary.keys() == active.keys()
    differences = 0
    for key, batch in summary.items():
        types = {r['kind']: int(r['paths']) for r in batch}
        assert len(batch) == 5 and set(types) == {'identical', 'absent', 'bound', 'lists', 'both'}
        total = sum(types.values())
        differences += total - types['identical']
        for r in batch:
            assert len(bytes.fromhex(r['sha256'])) == 32 and int(r['to']) == 1980
            visits, largest = number(r, 'visits', 'largest')
            if r['kind'] == 'identical':
                assert visits == largest == 0
            else:
                assert visits >= int(r['paths']) and 0 < largest <= visits
        for r in active[key]:
            count, missing, extra, changed = number(r, 'frontier_count', 'missing', 'extra', 'changed')
            assert total-types['absent'] <= count <= total
            assert missing+extra <= types['absent']
            assert changed <= min(count-extra, total)-types['identical']
        if key[1] == '1923':
            assert types['absent'] == {'A': 40, 'B': 19}[key[0]]
    print(f'Aggregate counts reconciled for {differences} paths with differing policy records')


def storage(dest):
    records = rows(dest/'cold.csv')
    for batch in group(records, 'case', 'stage', 'storage').values():
        assert len(batch) == 3 and len({r['bytes'] for r in batch}) == 1
    cold = group(records, 'case', 'rep')
    assert set(cold) == {(name, str(rep)) for name in archives for rep in (1, 2, 3)}
    for key, batch in cold.items():
        for row in batch:
            resources(row)
        sizes = {(r['stage'], r['storage']): int(r['bytes']) for r in batch}
        assert len(batch) == len(sizes) == 8
        for codec in ['plain', 'zstd']:
            assert sizes['save', codec] == sizes['load', codec]
            assert sizes['partition', codec] > sizes['save', codec]
        assert sizes['previous', 'plain'] == sizes['partition', 'plain']
        assert sizes['restore', 'plain'] == sizes['save', 'plain'] > sizes['save', 'zstd']
    records = rows(dest/'activate.csv')
    reopened = rows(dest/'reopened.csv')
    kinds = {r['kind']: int(r['paths']) for r in reopened}
    assert len(reopened) == 3 and kinds == {'absent': 169, 'identical': 31659, 'lists': 3838}
    for r in reopened:
        assert r['family'] == 'E20' and number(r, 'cut', 'to') == (1899, 1956)
        assert len(bytes.fromhex(r['sha256'])) == 32
        assert (0 < int(r['largest']) <= int(r['visits'])) == (r['kind'] != 'identical')
    for batch in group(records, 'case', 'pairs', 'rebuild').values():
        assert len(batch) == 6
        assert len({number(r, 'choices', 'frontier_count', 'missing', 'extra', 'states_missing',
                           'build_removed', 'build_refuted') for r in batch}) == 1
    active = group(records, 'case', 'pairs', 'rep')
    assert set(active) == {(name, mode, rep) for name, rep in cold for mode in ('auto', 'scaled', 'selective')}
    for key, batch in active.items():
        assert len(batch) == 4
        for r in batch:
            resources(r)
            if r['case'] == 'E20-h1874':
                assert sum(kinds.values())-kinds['absent'] <= int(r['frontier_count']) <= sum(kinds.values())
                assert sum(number(r, 'missing', 'extra')) <= kinds['absent']
            if r['rebuild'] == 'intersect':
                assert int(r['build_jobs']) == int(r['count'])
        control = next(int(r['frontier_count']) for r in batch if r['rebuild'] == 'off')
        for subset in group(batch, 'rebuild').values():
            assert {r['storage'] for r in subset} == {'plain', 'zstd'}
            for row in subset:
                assert int(row['frontier_count']) == control-int(row['missing'])+int(row['extra'])
    stops = rows(dest/'interrupt.csv')
    assert len(stops) == 9 and {r['point'] for r in stops} == {'before', 'replay', 'after', 'cursor', 'donation', 'range'}
    for row in stops:
        if row['point'] == 'range':
            assert number(row, 'cut', 'owners') == (42, 477)
            assert 0 < int(row['start']) == int(row['forwarded'])
            assert 0 < int(row['ranges']) <= int(row['between'])
            assert sum(number(row, 'start', 'between')) == int(row['donated'])
        else:
            assert int(row['owners']) == {27: 9230, 42: 8862}[int(row['cut'])]
        if row['point'] in ('donation', 'range'):
            assert 0 < int(row['between']) <= int(row['donated'])
    for batch in group(stops, 'cut', 'owners').values():
        assert len({r['sha256'] for r in batch}) == 1
    spill, = rows(dest/'spill.csv')
    assert int(spill['peak']) >= int(spill['limit']) > 0
    assert 0 < int(spill['ranges']) <= int(spill['donated'])
    assert 0 < int(spill['pending']) <= int(spill['donated'])
    assert 0 < int(spill['finished']) < int(spill['kept']) == baseline['A'][3]
    assert sum(number(spill, 'rejected', 'kept')) == baseline['A'][1]
    whole, = [r for r in rows(dest/'late.csv') if r['family'] == 'A' and r['mode'] == 'grid']
    assert number(spill, 'choices', 'probes', 'capped') == number(whole, 'choices', 'probes', 'capped')
    print(f'Cold stages, reactivation, mid-round memory stop and {len(stops)} interruption checks passed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--collect', type=Path, help='build the compact results from the local run directories')
    parser.add_argument('--graphs', action='store_true', help='recompute finite extensions and both rolling graphs')
    parser.add_argument('--results', type=Path, default=here/'results')
    args = parser.parse_args()
    if args.collect:
        collect(args.collect, args.results)
    searches(args.results)
    rounds(args.results)
    tapes(args.results)
    cuts(args.results)
    continuations(args.results, compute=args.graphs and not args.collect)
    ranges(args.results)
    storage(args.results)
    assert (args.results/'costs.md').read_text() == '\n'.join(render(args.results))+'\n'
    assert (args.results/'explorer.html').read_text() == explorer(args.results)
    if args.graphs:
        graphs()
