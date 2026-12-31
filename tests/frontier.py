"""Physical-board, ordering, queue compression and checkpoint tests."""
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/'experiments'/'boundary-relations'))
sys.path.insert(0, str(root/'experiments'/'frontier'))
from montage import recover, verify
from physical_oracle import enumerate_boards
import primitive
import verify_records
from check_replays import literal
from queue_stats import trajectory
from replay_policy import records

binary = Path(sys.argv[1]).resolve()
search = [binary, 'llsss', '--adaptive-returns=frontier', '--partials', 'none',
          '--frontier-cache', '1024', '--phase-progress', '--phase-timings']


def run(*args, code=0):
    z = subprocess.run(args, capture_output=True, text=True, timeout=40)
    if z.returncode != code:
        raise AssertionError((args, z.returncode, z.stdout[-800:], z.stderr[-800:]))
    return z.stdout + z.stderr


def status(*args):
    trace = run(*args, '--status-output', 'result.json', '--partial-output', 'ship.rle')
    data = json.loads(Path('result.json').read_text())
    assert data['return_engine'] == 'frontier', data
    return data, trace


def physical():
    # Enumerate initial boards in physical space and evolve on an
    # infinite plane. Include the last impossible and first possible W.
    for rule, k, p, width, edge, limit in [
            ('B346/S125678', 3, 7, 6, 'odd', 63),
            ('B358/S03478', 2, 7, 7, 'even', 61),
            ('B357/S017', 1, 7, 7, 'even', 62),
            ('B34/S346', 1, 8, 6, 'odd', 68),
            ('B3/S23', 2, 5, 11, 'bg', 30),
            ('B36/S245', 3, 8, 10, 'even', 48)]:
        _, solutions = enumerate_boards(rule, k, p, False, width, edge, limit)
        first = min(solutions, default=None)
        args = ['--rule', rule, '--left-edge', edge, f'{k}c{p}-f2b', f'@bg({width})']
        for goal in ([first-1, first] if first else [limit]):
            for mode in ['chronological', 'projected', 'irregular', 'cycle']:
                data, _ = status(*search, *args, '--frontier-order', mode, '--return-by', str(goal),
                                 '--frontier-lookahead', '7', '--threads', '2')
                assert data['reason'] == ('completion' if goal == first else 'bounded'), (args, data)
                if goal == first:
                    assert data['height'] == goal
                    verify(Path('ship.rle').read_text(), rule, k, p, width, edge, False, goal)
                else:
                    assert not Path('ship.rle').read_bytes()

    # Unbounded runs cannot use a finite ending to bypass the irregular
    # part of the search. Exercise the positive case across several cuts.
    for mode in ['projected', 'irregular', 'cycle']:
        data, log = status(*search, '--rule', 'B346/S125678', '--symmetry', 'odd',
                           '3c7-w7', '--frontier-order', mode, '--frontier-step', '8',
                           '--frontier-lookahead', '7', '--frontier-pairs', '128')
        assert data['reason'] == 'completion' and data['height'] == 63
        assert re.search(r'reused=[1-9]', log)
        if mode == 'irregular':
            assert re.search(r'reordered=[1-9]', log)
        if mode == 'cycle':
            assert re.search(r'bands=[1-9]', log) and re.search(r'paths=[1-9]', log)
        verify(Path('ship.rle').read_text(), 'B346/S125678', 3, 7, 6, 'odd', False, 63)
    for w in (54, 55):
        # Non-totalistic 3c/8 control also covered by boundary_search.py.
        data, _ = status(*search, '--rule', 'B2e3ai4r5i/S2ace3ejnq4ij', '--symmetry', 'odd',
                         '3c8-w5', '--frontier-order', 'irregular', '--return-by', str(w),
                         '--frontier-step', '8', '--frontier-pairs', '128')
        assert data['reason'] == ('bounded' if w == 54 else 'completion')


def record_partials():
    for rule, edge, spec, expected in [
            ('B358/S03478', 'even', '2c7-w8', 61),
            ('B37/S24678', 'odd', '2c9-w7', 82),
            ('B36/S245', 'asymmetric', '3c8-w6', None)]:
        output = Path(edge + '.rle')
        run(binary, 'llsss', '--adaptive-returns=frontier', '--rule', rule,
            '--symmetry', edge, spec, '--threads', '2', '--frontier-step', '9',
            '--frontier-lookahead', '9', '--partials', 'record', '--partial-output', output)
        longest = Path('longest.rle')
        phase = Path('phase.rle') if expected else None
        verify_records.audit(output, rule, edge, longest, phase)
        items = list(verify_records.blocks(output))
        partials = [s for s in items if s.startswith('#C llsss partial')]
        assert longest.read_text() == partials[-1]
        if expected:
            assert len(items) == len(partials)+1
            assert verify_records.check(items[-1], rule, edge)[:2] == ('completion', expected)
            # Remove the first live run without changing the width of
            # the montage. The altered ship must fail the physical test.
            lines = items[-1].splitlines()
            lines[3] = lines[3].replace('o', 'b', 1)
            try:
                verify_records.check('\n'.join(lines), rule, edge)
            except ValueError:
                pass
            else:
                raise AssertionError('accepted damaged montage')
        else:
            assert items == partials


def period_nine():
    # Phase 1 has five active physical rows. Exhaust all 2^20
    # assignments of the four independent columns on those rows.
    rule = 'B37/S24678'
    assert enumerate_boards(rule, 2, 9, False, 6, 'odd', 82, phase=1) == (20, {82: 1})
    for order in ['chronological', 'projected', 'irregular', 'cycle']:
        for limit in [81, 82, None]:
            bound = ['--return-by', str(limit)] if limit else []
            data, _ = status(*search, '--rule', rule, '--symmetry', 'odd', '2c9-w7',
                             '--threads', '2', '--frontier-order', order, '--frontier-step', '9',
                             '--frontier-lookahead', '9', *bound)
            if limit == 81:
                assert data['reason'] == 'bounded'
            else:
                assert data['reason'] == 'completion' and data['height'] == 82
                verify(Path('ship.rle').read_text(), rule, 2, 9, 6, 'odd', False, 82)

    # At 4c/9 the shared lower-row test can change the search tree.
    # Check all 256 initial boards at the first possible return.
    rule, k, p, w, birth, survival = primitive.FOUR_NINTHS
    boards = list(primitive.enumerate_strip(k, p, w, birth, survival, even=True))
    assert [(h, period) for h, period, _ in boards] == [(w, p)]
    for pairs in ('auto', 'scaled', 'delayed', 'selective', '0', '16'):
        args = [*search, '--rule', rule, '--symmetry', 'even', '4c9-w4',
                '--threads', '1', '--frontier-step', '9', '--frontier-lookahead', '9',
                '--frontier-pairs', pairs]
        data, _ = status(*args, '--return-by', str(w-1))
        assert data['reason'] == 'bounded'
        for bound in (['--return-by', str(w)], []):
            data, _ = status(*args, *bound)
            assert data['reason'] == 'completion' and data['height'] == w
            # The montage includes the mirrored halo on both sides.
            assert recover(Path('ship.rle').read_text(), rule, k, p, 5, 'even', False, w) == boards[0][2]

    # Check that the saved mode survives a pause. Use an exhaustion
    # with distinct trial counts so dropping the option is visible.
    args = [*search, '--symmetry', 'odd', '4c9-w13', '--frontier-cache', '0',
            '--threads', '1', '--frontier-step', '9', '--frontier-lookahead', '9']
    base, _ = status(*args)
    seen = {base['choices']}
    for mode in ('scaled', 'delayed', 'selective'):
        result, _ = status(*args, '--frontier-pairs', mode)
        assert base['reason'] == result['reason'] == 'exhausted'
        assert result['choices'] not in seen
        seen.add(result['choices'])
        part, _ = status(*args, '--frontier-pairs', mode, '--frontier-until', '28',
                         '--savedir', mode, '--save', 'pause')
        assert part['frontier_height'] == 28
        rest, _ = status(binary, 'llsss', '--load', part['checkpoint'], '--threads', '1')
        assert rest['reason'] == 'exhausted'
        assert (rest['choices'], rest['kept']) == (result['choices'], result['kept'])

    # The rightmost live cell would cause an exterior birth under B1.
    for speed in ['c9', '2c9', '3c9', '4c9']:
        result, _ = status(*search, '--rule', 'B1/S', speed+'-w20', '--threads', '2')
        assert result['reason'] == 'exhausted'


def tied_phases():
    # At unreduced speeds several rows share one physical W. The
    # nonwrapping phases change when a queue ends inside a tile.
    for rule, k, p, width, edge, w in [
            ('B356/S01247', 2, 6, 5, 'odd', 23),
            ('B356/S1248', 2, 8, 5, 'odd', 34),
            ('B34/S0345', 3, 9, 5, 'even', 22),
            ('B24/S024', 3, 9, 4, 'odd', 34)]:
        _, solutions = enumerate_boards(rule, k, p, False, width, edge, w)
        assert solutions == {w: 1}
        args = [*search, '--rule', rule, '--left-edge', edge, f'{k}c{p}-f2b', f'@bg({width})',
                '--threads', '2', '--frontier-step', '5', '--frontier-lookahead', '7']
        data, _ = status(*args, '--return-by', str(w-1))
        assert data['reason'] == 'bounded'
        data, _ = status(*args, '--return-by', str(w))
        assert data['reason'] == 'completion' and data['height'] == w*k
        verify(Path('ship.rle').read_text(), rule, k, p, width, edge, False, w*k)
        # Stop and reload inside both the first active tile and a
        # later tile. All slots and the first-activity test must survive.
        settings = [*args, '--search-name', 'tied']
        for h in (2*p+1, 3*p-1, 3*p+1):
            data, _ = status(*settings, '--frontier-until', str(h))
            assert data['reason'] == 'row_limit' and data['frontier_height'] == h, data
            settings = [binary, 'llsss', '--load', data['checkpoint']]
        data, _ = status(*settings)
        assert data['reason'] == 'completion' and data['height'] == w*k
        verify(Path('ship.rle').read_text(), rule, k, p, width, edge, False, w*k)

    # These ships really require all physical phases. A reduction to
    # c/3 or c/4 would miss every one of them. Check each montage against
    # the full set of boards obtained independently in physical space.
    for rule, k, p, w, birth, survival in primitive.CASES:
        boards = list(primitive.enumerate_strip(k, p, w, birth, survival))
        assert [(h, period) for h, period, _ in boards] == [(w, p)]*k
        args = [*search, '--rule', rule, '--symmetry', 'odd', f'{k}c{p}-w3',
                '--threads', '1', '--frontier-step', '4', '--frontier-lookahead', '5']
        data, _ = status(*args, '--return-by', str(w-1))
        assert data['reason'] == 'bounded'
        for bounded in (True, False):
            if bounded:
                data, _ = status(*args, '--return-by', str(w))
            else:
                stop, _ = status(*args, '--frontier-until', str(2*p+1), '--search-name', 'least')
                assert stop['reason'] == 'row_limit'
                data, _ = status(binary, 'llsss', '--load', stop['checkpoint'])
            assert data['reason'] == 'completion' and data['height'] == w*k
            phases = recover(Path('ship.rle').read_text(), rule, k, p, 4, 'odd', False, w*k)
            assert any(phases == example for _, _, example in boards)


def wide_queue():
    # First breadth layer of a real 20-bit odd strip. Keep ascending
    # order so we can select the child with first live row 0x42108.
    # Eight independent copies of a c/3 ship fit across all 39 cells.
    # The 20-bit layout can leave large domains implicit. Such small
    # blocks stay literal even in a compressed queue.
    storage = 'zstd' if '--zstd' in sys.argv else 'plain'
    pause, _ = status(*search, '--rule', 'B24/S024', '--symmetry', 'odd', 'c3-w39',
                      '--frontier-storage', storage,
                      '--return-by', '34', '--frontier-cache', '0', '--frontier-lookahead', '0',
                      '--frontier-until', '7', '--threads', '1', '--search-name', 'wide')
    assert pause['reason'] == 'row_limit' and pause['frontier_levels'] == {'7': 1796}
    assert pause['partition_units'] == 1796 and not pause['exhausted']
    run(binary, 'partition', '--load', pause['checkpoint'], '--materialize',
        '--parts', '1796', '--part', '1002', '--output', 'wide-parts',
        '--', '--status-output', 'wide.json')
    child = json.loads(Path('wide.json').read_text())
    assert child['frontier_levels'] == {'7': 1}
    tag = b'YNRF' if storage == 'zstd' else b'XNRF'
    assert tag in Path(child['checkpoint']).read_bytes()[:4096]
    result, _ = status(binary, 'llsss', '--load', child['checkpoint'],
                       '--frontier-step', '8', '--frontier-lookahead', '32')
    assert result['reason'] == 'completion' and result['height'] == 34
    params = Path('ship.rle').read_text(), 'B24/S024', 1, 3, 22, 'odd', False, 34
    verify(*params)
    phases = recover(*params)
    assert sum(1 << x for x, y in phases[0] if y == 2 and x >= 0) == 0x42108
    assert max(x for phase in phases for x, y in phase) == 19


def queues():
    # The closing choice of a reversed pair changes the EARLIER row.
    # A wrong common-prefix length corrupts this case around depth 28.
    args = [*search, '--symmetry', 'odd', '2c7-w11', '--frontier-cache', '0',
            '--frontier-step', '4', '--threads', '3']
    for mode in ['chronological', 'projected', 'irregular']:
        previous = None
        for look in ['0', '4']:
            data, log = status(*args, '--frontier-order', mode, '--frontier-lookahead', look)
            assert data['reason'] == 'exhausted' and data['deepest_prefix'] == 193, data
            if mode != 'chronological':
                assert re.search(r'reordered=[1-9]', log), log[-400:]
            layers = {int(h): int(n) for h, n in re.findall(r'frontier depth=(\d+) in=\d+ generated=(\d+)', log) if int(n)}
            if previous is not None:
                assert layers == previous, (mode, previous, layers)
            previous = layers
            if mode == 'projected' and look == '0':
                assert (data['choices'], data['kept']) == (605606, 317853), data
    # Repeated windows at multiple depths, and a one-row difference
    # between an exhaustive negative and a verified completion.
    for w in [91, 92]:
        data, trace = status(*search, '--rule', 'B24567/S568', '--left-edge', 'odd',
                             'c3-f2b', '@bg(7)', '--return-by', str(w), '--threads', '1')
        assert re.search(r'duplicates=[1-9]', trace)
        assert data['reason'] == ('bounded' if w == 91 else 'completion')
        if w == 92:
            verify(Path('ship.rle').read_text(), 'B24567/S568', 1, 3, 7, 'odd', False, w)

    # The carry is transient. A zero threshold still performs the
    # shared lower-row test, but cannot reuse a prior table.
    for spec, edge, depth in [('3c8-w12', 'even', 142), ('2c5-w15', 'odd', 76)]:
        for threshold in [0, 16, 128]:
            data, trace = status(*search, '--rule', 'B36/S245', '--symmetry', edge, spec,
                                 '--frontier-step', '8', '--frontier-lookahead', '8',
                                 '--frontier-pairs', str(threshold), '--threads', '2')
            assert data['reason'] == 'exhausted' and data['deepest_prefix'] == depth, data
            assert bool(re.search(r'reused=[1-9]', trace)) == bool(threshold)
            assert re.search(r'proved=[1-9]', trace)
        data, trace = status(*search, '--rule', 'B36/S245', '--symmetry', edge, spec,
                             '--frontier-order', 'cycle', '--frontier-lookahead', '8',
                             '--frontier-step', '8', '--threads', '2')
        assert data['reason'] == 'exhausted'
        for field in ['overflow', 'empty', 'paths']:
            assert re.search(field + r'=[1-9]', trace), trace[-500:]


def capped_probe():
    # A capped probe must retain its first untried choice. These early
    # ten-bit families usually hit the limit before 64 rows. The saved
    # lower bounds also exercise several different stop depths.
    args = [*search, '--rule', 'B36/S245', '--symmetry', 'even', '3c8-w20',
            '--frontier-cache', '0', '--frontier-order', 'chronological',
            '--frontier-step', '1', '--threads', '1', '--save', 'pause']
    first, trace = status(*args, '--frontier-lookahead', '64', '--frontier-until', '17',
                          '--savedir', 'early')
    capped = int(re.search(r'capped=(\d+)', trace)[1])
    inputs = list(records(Path(first['checkpoint'])))
    assert capped and len(inputs) == first['frontier_count']
    assert sum(bool(bound) for _, bound, _ in inputs) > len(inputs)-capped
    ship = trajectory(root/'experiments/frontier/ships/b36s245-3c8-w20even-span2120.rle')[-1]
    matched = False
    lower = {}
    for path, bound, domains in inputs:
        assert not bound or bound[0] in domains[0]
        lower[path] = bound[0] if bound else 0
        x = path+bound
        for h in range(len(path), len(x)):
            assert literal(x[h-16], x[h-8], x[h]) == x[h-5]
        if path == tuple(ship[:17]):
            assert bound <= tuple(ship[17:17+len(bound)])
            matched = True
    assert matched

    # Compare one unprobed step with a fresh expansion, filtering only
    # the choices strictly below the stored bound. Equality is allowed.
    fresh, _ = status(*args, '--frontier-lookahead', '0', '--frontier-until', '18',
                      '--savedir', 'unfiltered')
    resumed, trace = status(binary, 'llsss', '--load', first['checkpoint'], '--threads', '1',
                            '--save', 'pause', '--savedir', 'filtered', '--phase-timings',
                            '--frontier-lookahead', '0', '--frontier-until', '18')
    assert re.search(r'proved=[1-9]', trace)
    expected = {path for path, _, _ in records(Path(fresh['checkpoint']))
                if path[:-1] in lower and path[-1] >= lower[path[:-1]]}
    actual = {path for path, _, _ in records(Path(resumed['checkpoint']))}
    assert expected == actual and tuple(ship[:18]) in actual
    assert any(path[-1] == lower[path[:-1]] > 0 for path in actual)


def checkpoint():
    # Stop after real work, split disjoint groups and compare the sum
    # with an uninterrupted control. No duplicate cache in this test.
    args = [*search, '--symmetry', 'odd', '2c7-w11', '--frontier-cache', '0',
            '--frontier-order', 'irregular', '--frontier-step', '5', '--frontier-lookahead', '5']
    base, _ = status(*args)
    cmd = [*args, '--save', 'pause', '--status-output', 'stop.json', '--partial-output', 'stop.rle']
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
        for line in proc.stdout:
            if 'frontier depth=20 ' in line:
                proc.send_signal(signal.SIGINT)
                break
        out, _ = proc.communicate(timeout=15)
        assert proc.returncode == 130, (proc.returncode, out[-600:])
    first = json.loads(Path('stop.json').read_text())
    assert first['partition_units'] >= 2 and first['frontier_count'] > 0
    cp = first['checkpoint']
    resumed, _ = status(binary, 'llsss', '--load', cp, '--threads', '3')
    assert resumed['reason'] == 'exhausted'
    for field in ['choices', 'kept']:
        assert resumed[field] == base[field], (field, base, resumed)
    run(binary, 'partition', '--load', cp, '--materialize', '--parts', '2',
        '--output', 'parts', '--', '--status-output', '{name}.json')
    done = [first]
    count = 0
    for i in (1, 2):
        part = json.loads(Path(f'save-{i}.json').read_text())
        count += part['frontier_count']
        result, _ = status(binary, 'llsss', '--load', part['checkpoint'], '--threads', '2')
        assert result['reason'] == 'exhausted'
        done.append(result)
    assert count == first['frontier_count']
    for field in ['choices', 'kept']:
        assert sum(x[field] for x in done) == base[field], (field, base, done)
    limited, _ = status(binary, 'llsss', '--load', cp, '--max-memory', '1', '--save', 'none')
    assert limited['reason'] == 'memory_cap' and limited['choices'] == first['choices']
    # The manager must keep the parent height while materializing, and
    # finish all pending branches. A one-byte limit forces recursive splits.
    manager = [sys.executable, root/'scripts'/'rlife_manager.py']
    run(*manager, 'start', 'depth', '--binary', binary, '--max-memory', '1GiB',
        '--', *args[2:], '--frontier-until', '23')
    limit = json.loads(Path('depth/state.json').read_text())
    assert limit['state'] == 'paused' and limit['pause_reason'] == {'kind': 'frontier', 'depth': 23}
    run(*manager, 'resume', 'depth', '--threads', '2')
    assert json.loads(Path('depth/state.json').read_text())['outcome'] == 'exhausted'
    run(*manager, 'start', 'managed', '--binary', binary, '--parts', '3',
        '--max-memory', '1', '--', '--load', cp, code=75)
    state = Path('managed/state.json')
    paused = json.loads(state.read_text())
    assert paused['pause_reason']['kind'] == 'memory' and paused['stack']
    branch = paused['active']['branch']
    saved = branch['frontier']
    summary = run(*manager, 'status', 'managed')
    assert f"saved_frontier={saved['height']}" in summary and f"prefixes={saved['count']}" in summary
    assert branch['height'] == first['height'] and saved['height'] >= first['frontier_height']
    run(*manager, 'resume', 'managed', '--max-memory', 'none', '--threads', '2')
    assert json.loads(state.read_text())['outcome'] == 'exhausted'
    results = [json.loads(path.read_text()) for path in Path('managed/attempts').glob('*.status.json')]
    for field in ['choices', 'kept']:
        assert first[field] + sum(s[field] for s in results if s['reason'] == 'exhausted') == base[field]
    # Order, lookahead and granularity are mutable when resuming.
    other, _ = status(binary, 'llsss', '--load', cp, '--frontier-order', 'chronological',
                      '--frontier-step', '7', '--frontier-lookahead', '0')
    assert other['reason'] == 'exhausted' and other['deepest_prefix'] == base['deepest_prefix']
    damaged = bytearray(Path(cp).read_bytes())
    damaged[-1] ^= 1
    Path('bad').write_bytes(damaged)
    run(binary, 'llsss', '--load', 'bad', code=2)


with tempfile.TemporaryDirectory() as work:
    os.chdir(work)
    physical()
    record_partials()
    period_nine()
    tied_phases()
    wide_queue()
    queues()
    capped_probe()
    if os.name == 'posix':
        checkpoint()
    for bad in [['--frontier-step', '33', '2c5-w11'], ['--frontier-lookahead', '65', '2c5-w11'],
                ['--frontier-pairs', '129', '2c5-w11'], ['--frontier-pairs', '0', '2c7-w11'],
                ['--frontier-pairs', 'scaled', '2c7-w11'],
                ['--frontier-pairs', 'delayed', '2c7-w11'], ['--frontier-pairs', 'selective', '2c7-w11'],
                ['--frontier-order', 'invalid', '2c5-w11'], ['--frontier-order', 'irregular', '2c6-w11'],
                ['c4d-w11'], ['c2-w9'], ['c10-w10'], ['--frontier-order', 'cycle', '3c9-w11'],
                ['4c9-w21'], ['--frontier-until', '0', '2c9-w7']]:
        run(*search, *bad, code=2)
    run(binary, 'llsss', '--adaptive-returns=rows', '--frontier-step', '4', '2c5-w11', code=2)
print('Breadth-first frontier regression passed')
