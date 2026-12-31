"""Render comparable resource totals from the complete search and active-cut tables."""
from collections import defaultdict
import csv
import json
from pathlib import Path
from statistics import median


def measurements(path, fields):
    batches = defaultdict(list)
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            batches[tuple(row[k] for k in fields)].append(row)
    for keys, rows in batches.items():
        wall = median(float(r['wall']) for r in rows)
        cpu = median(float(r['user'])+float(r['system']) for r in rows)
        peak = max(int(r.get('peak_rss') or r['max_rss_bytes']) for r in rows)
        yield keys, rows[0], (wall, cpu, peak/1e6)


def costs(path):
    with path.open(newline='') as stream:
        data = list(csv.DictReader(stream))
    active = path.stem == 'active'
    series = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for row in data:
        name = row['family' if active else 'case']
        series[name][row['mode']][int(row['rep'])].append(row)
    for name, settings in series.items():
        control = 'off' if 'off' in settings else 'control'
        for mode in ('off', 'control', 'cutoff', 'grid', 'scaled', 'delayed', 'selective', 'projected',
                     'zstd', 'selective-zstd', 'original'):
            if mode not in settings:
                continue
            walls, cpus, peak, choices, ratios = [], [], [], [], []
            for rep, pair in settings[mode].items():
                assert len(pair) == (2 if active else 1)
                walls.append(sum(float(r['wall']) for r in pair))
                cpus.append(sum(float(r['user'])+float(r['system']) for r in pair))
                peak.append(max(int(r['max_rss_bytes']) for r in pair))
                choices.append(sum(int(r['layer_choices' if active else 'choices']) for r in pair))
                reference = sum(float(r['wall']) for r in settings[control][rep])
                ratios.append(walls[-1]/reference)
            yield name, mode, median(walls), median(cpus), max(peak), median(choices), ratios


def answers(dest):
    groups = defaultdict(list)
    for name in ['serial', 'parallel', 'scale', 'relief', 'forward']:
        with (dest/(name+'.csv')).open(newline='') as stream:
            for row in csv.DictReader(stream):
                groups[row['case']].append(row)
    yield '## Complete searches'
    yield ''
    yield 'The run counts include every build and worker count below.'
    yield 'Each link opens a distinct saved file. Width 13 and width 15 can'
    yield 'encode the same physical return in different frames.'
    yield ''
    yield '| Case | Rule | Geometry | Symmetry | Runs | Answer |'
    yield '|---|---|---|---|---:|---|'
    for name, group in groups.items():
        first = group[0]
        if first['answer'] == 'completion':
            files = {r['witness'][:12]: (int(r['height']), int(r['cells'])) for r in group}
            result = ', '.join(f'[W = {w}, {cells} cells](ships/{name}-{key}.rle)'
                               for key, (w, cells) in sorted(files.items()))
        elif first['answer'] == 'bounded':
            result = f'No return through W = {first["bound"]}'
        else:
            result = 'Exhausted'
        yield (f'| {name} | {first["rule"]} | {first["geometry"]} | {first["edge"]} | '
               f'{len(group)} | {result} |')
    yield ''
    yield '## Changing the worker count'
    yield ''
    yield 'Chronological control at one and eight workers. Speedup divides the'
    yield 'one-worker median by the eight-worker median. CPU compares total'
    yield 'processor time at eight workers to one. Timings include process startup.'
    yield 'The single-worker runs shared the machine with other searches.'
    yield ''
    yield '| Case | 1 worker s | 8 workers s | Speedup | CPU ratio | 1 worker MB | 8 workers MB |'
    yield '|---|---:|---:|---:|---:|---:|---:|'
    base = {name: (wall, cpu, peak) for name, mode, wall, cpu, peak, *_ in costs(dest/'serial.csv') if mode == 'off'}
    for name, mode, wall, cpu, peak, *_ in costs(dest/'parallel.csv'):
        if mode == 'off':
            one, prior, maximum = base[name]
            yield (f'| {name} | {one:.3f} | {wall:.3f} | {one/wall:.2f}× | {cpu/prior:.3f} | '
                   f'{maximum/1e6:.1f} | {peak/1e6:.1f} |')


def render(dest):
    yield '# Measured costs'
    yield ''
    yield 'See the [methods, case definitions and conclusions](../README.md).'
    yield 'Wall seconds, total CPU seconds and choices are medians across runs.'
    yield 'Peak MB is the largest resident size observed, in decimal megabytes.'
    yield 'For A and B each run includes the first cut and the common continuation.'
    yield 'The ratio divides elapsed time by the matching `off` run within the same'
    yield 'repetition. Brackets show the smallest and largest ratios. Lower is faster.'
    yield 'Startup and shutdown can dominate small searches.'
    yield ''
    yield from answers(dest)
    for table, label in [('active', 'Archived jobs through h = 1,923'), ('serial', 'One worker'),
                         ('parallel', 'Eight workers'), ('scale', 'Wide search with fixed batches'),
                         ('relief', 'Wide search with idle workers accepting sibling ranges'),
                         ('forward', 'Wide search with the final build')]:
        yield ''
        yield f'## {label}'
        yield ''
        yield f'[Individual runs]({table}.csv)'
        yield ''
        yield '| Case | Setting | Runs | Wall s | CPU s | Peak MB | Choices | Time ratio |'
        yield '|---|---|---:|---:|---:|---:|---:|---:|'
        for name, mode, wall, cpu, peak, choices, ratios in costs(dest/(table+'.csv')):
            ratio = f'{median(ratios):.3f}'
            if mode != 'off' and len(ratios) > 1:
                ratio += f' [{min(ratios):.3f}, {max(ratios):.3f}]'
            yield (f'| {name} | {mode} | {len(ratios)} | {wall:.3f} | {cpu:.3f} | '
                   f'{peak/1e6:.1f} | {choices:,.0f} | {ratio} |')
    yield ''
    yield '## Publishing unopened records'
    yield ''
    yield 'The [last wide series](forward.csv) also runs chronological and selective'
    yield 'controls. Only the three policies below use the new handoff.'
    yield 'Each row is a single O120 search. Ranges and unopened records are'
    yield 'included in the total number of donations.'
    yield ''
    yield '| Setting | Wall s | CPU s | Peak MB | Donations | Ranges | Unopened | Peak pending blocks |'
    yield '|---|---:|---:|---:|---:|---:|---:|---:|'
    for (mode,), row, cost in measurements(dest/'forward.csv', ['mode']):
        if mode not in ('grid', 'cutoff', 'control'):
            continue
        counters = ' | '.join(f'{int(row[k]):,}' for k in ('donated', 'ranges', 'forwarded', 'pending_peak'))
        yield f'| {mode} | {cost[0]:.3f} | {cost[1]:.3f} | {cost[2]:.1f} | {counters} |'
    yield ''
    yield '## Checkpoint I/O'
    yield ''
    yield 'Three runs per [stage and archive](cold.csv). File size is the sum'
    yield 'over all four children for partitioning. Restore produces plain bytes.'
    yield ''
    yield '| Archive | Stage | Format | Wall s | CPU s | Peak MB | File MB |'
    yield '|---|---|---|---:|---:|---:|---:|'
    for (case, stage, codec), row, cost in measurements(dest/'cold.csv', ['case', 'stage', 'storage']):
        yield (f'| {case} | {stage} | {codec} | {cost[0]:.3f} | {cost[1]:.3f} | {cost[2]:.1f} | '
               f'{int(row["bytes"])/1e6:.2f} |')
    yield ''
    yield '## Reactivating a partition'
    yield ''
    yield 'Three runs per [setting](activate.csv). Removed counts domain entries'
    yield 'eliminated by replay. Output counts the next unprobed cut.'
    yield ''
    yield '| Archive | Pairs | Rebuild | Format | Wall s | CPU s | Peak MB | Removed | Choices | Output |'
    yield '|---|---|---|---|---:|---:|---:|---:|---:|---:|'
    fields = ['case', 'pairs', 'rebuild', 'storage']
    for keys, row, cost in measurements(dest/'activate.csv', fields):
        counts = ' | '.join(f'{int(row[k]):,}' for k in ('build_removed', 'choices', 'frontier_count'))
        yield f'| {" | ".join(keys)} | {cost[0]:.3f} | {cost[1]:.3f} | {cost[2]:.1f} | {counts} |'


def explorer(dest):
    """Embed just the chart values, using the same aggregation as the printed tables."""
    data = {'search': {}, 'early': {}, 'io': {}, 'ranges': {}, 'activation': {}}
    for suite, label in [('forward', 'Final build'), ('relief', 'Idle workers take ranges'),
                         ('scale', 'Fixed batches'), ('serial', '1 worker'), ('parallel', '8 workers'),
                         ('active', 'Archived job')]:
        file = dest/(suite+'.csv')
        with file.open(newline='') as stream:
            cases = {r.get('case', r.get('family')): r for r in csv.DictReader(stream)}
        for name, mode, wall, cpu, peak, choices, ratios in costs(file):
            row = cases[name]
            if suite == 'active':
                detail = 'B36/S245 · 3c/8 even-20 · h = 1,898 → 1,922 → 1,923'
            else:
                answer = dict(completion='Ship found', exhausted='Exhausted',
                              bounded=f'No return through W = {row["bound"]}')[row['answer']]
                detail = f'{row["rule"]} · {row["geometry"]} · {row["edge"]} · {answer}'
                if name == 'O120':
                    detail += ' · 8 workers'
                if name in ('L7', 'L8', 'O19', 'C15'):
                    detail += ' · Held out'
            entry = data['search'].setdefault(name+' · '+label, [detail, len(ratios), {}])
            entry[2][mode] = [round(wall, 6), round(cpu, 6), peak/1e6, choices]
    for (case, stage, codec), row, cost in measurements(dest/'cold.csv', ['case', 'stage', 'storage']):
        data['io'].setdefault(case, {})[stage+' '+codec] = [*cost, int(row['bytes'])/1e6]
    for (case, pairs, rebuild, codec), row, cost in measurements(
            dest/'activate.csv', ['case', 'pairs', 'rebuild', 'storage']):
        entry = data['activation'].setdefault(case, {}).setdefault(pairs, {})
        counts = [int(row[k]) for k in ['choices', 'count', 'frontier_count', 'build_refuted', 'build_removed']]
        entry[rebuild+' '+codec] = [*cost, *counts]
    with (dest/'ranges.csv').open(newline='') as stream:
        for r in csv.DictReader(stream):
            entry = data['ranges'].setdefault(r['family']+'.'+r['cut'], {})
            entry[r['kind']] = [int(r[k]) for k in ['paths', 'visits']]
    with (dest/'concentration.csv').open(newline='') as stream:
        for r in csv.DictReader(stream):
            key = '.'.join(r[k] for k in ('family', 'limit', 'h'))
            fields = ['choices', 'hit_count', 'productive', 'effective', 'peak', 'ref_hit_rank']
            data['early'].setdefault(key, {})[r['mode']] = [float(r[k]) for k in fields]
    template = Path(__file__).with_name('explorer.in').read_text()
    payload = json.dumps(data, ensure_ascii=False, separators=(',', ':')).replace('<', r'\u003c')
    return template.replace('@@DATA@@', payload)


if __name__ == '__main__':
    print(*render(Path(__file__).resolve().parent/'results'), sep='\n')
