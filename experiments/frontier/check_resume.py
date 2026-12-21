"""Exercise a mixed-depth checkpoint and independently exhaust its parts."""
import argparse
import json
import os
from pathlib import Path
import random
import signal
import subprocess
import tempfile
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('binary', type=Path)
mode = parser.add_mutually_exclusive_group()
mode.add_argument('--donations', action='store_true',
                  help='exercise intermediate work sharing on HighLife width 12')
mode.add_argument('--wide', action='store_true',
                  help='interrupt and partition the untried ranges of a single 20-bit row')
mode.add_argument('--interrupts', type=int, metavar='N',
                  help='force a memory stop, then interrupt N times with different worker counts')
args = parser.parse_args()
exe = args.binary.resolve()
highlife = ['--adaptive-returns=frontier', '--rule', 'B36/S23', '3c7-w12',
            '--frontier-step', '16', '--frontier-lookahead', '0',
            '--frontier-cache', '0', '--phase-progress', '--partials', 'none']
expected = (511695227, 174316970)


def solve(*options, name='run', threads=None):
    output = Path(f'{name}.json')
    if threads is None:
        threads = 16 if args.donations else 3
    subprocess.run([exe, 'llsss', *options, '--status-output', output,
                    '--threads', str(threads)],
                   stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT, timeout=180, check=True)
    return json.loads(output.read_text())


def check():
    # Cache-free fixed policy gives an additive count even when splitting
    # a layer, changing worker count, or changing the order of the jobs.
    common = ['--adaptive-returns=frontier', '--rule', 'B36/S245', '--symmetry', 'even',
              '3c8-w16', '--frontier-step', '8', '--frontier-lookahead', '8',
              '--frontier-cache', '0', '--phase-progress', '--partials', 'none']
    if args.donations:
        common = highlife
    base = solve(*common, name='control')
    assert base['reason'] == 'exhausted'
    if args.donations:
        assert (base['choices'], base['kept']) == expected
    # Use real one-second safe points. A very fast machine may already be
    # between layers, so inspect successive snapshots until a mixed one.
    with subprocess.Popen([exe, 'llsss', *common, '--threads', '8' if args.donations else '1', '--save', 'pause',
                           '--checkpoint-seconds', '1', '--status-output', 'stop.json'],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
        try:
            for line in proc.stdout:
                if 'checkpoint saved:' not in line:
                    continue
                # Make a hard link to the last atomically replaced file so
                # the solver can continue saving while it is inspected.
                snapshot = Path('mixed')
                snapshot.unlink(missing_ok=True)
                os.link('saves/save_latest', snapshot)
                pause = solve('--load', snapshot, '--max-memory', '1', '--save', 'none', name='inspect')
                if len(pause['frontier_levels']) >= (3 if args.donations else 2):
                    proc.send_signal(signal.SIGINT)
                    break
            else:
                raise RuntimeError('No mixed layer observed. Try a slower single-thread run.')
            proc.communicate(timeout=30)
            assert proc.returncode == 130
        finally:
            if proc.poll() is None:
                proc.kill()

    assert pause['reason'] == 'memory_cap'
    assert sum(pause['frontier_levels'].values()) == pause['frontier_count']
    assert pause['frontier_goal'] - pause['frontier_height'] <= (16 if args.donations else 8)
    single = solve('--load', snapshot, '--save', 'none', name='single')
    assert single['reason'] == 'exhausted'
    fields = ['choices', 'kept']
    for key in fields:
        assert single[key] == base[key], (key, single, base)

    subprocess.run([exe, 'partition', '--load', snapshot, '--parts', '3', '--materialize',
                    '--output', 'parts', '--', '--status-output', '{name}.json'],
                   stdout=subprocess.DEVNULL, check=True, timeout=30)
    sizes, counts = [], [pause]
    for i in range(1, 4):
        part = json.loads(Path(f'save-{i}.json').read_text())
        sizes.append(part['frontier_count'])
        result = solve('--load', part['checkpoint'], '--save', 'none')
        assert result['reason'] == 'exhausted'
        counts.append(result)
    assert sum(sizes) == pause['frontier_count']
    for key in fields:
        assert sum(s[key] for s in counts) == base[key], (key, base, counts)
    print('Mixed frontier', pause['frontier_levels'],
          'counts', *sizes, 'exhausted', base['choices'], base['kept'])


def wide():
    # Single-threaded, ascending first layer. Select the median first
    # row, 50722, from 1144 distinct rows. Its next list has 2252 values.
    initial = solve('--adaptive-returns=frontier', '--rule', 'B36/S23', '2c9-w20',
                    '--frontier-cache', '0', '--frontier-lookahead', '0', '--frontier-until', '19',
                    '--partials', 'none', '--phase-timings', '--phase-progress', threads=1)
    assert initial['frontier_levels'] == {'19': 1144} and initial['partition_units'] == 1144
    subprocess.run([exe, 'partition', '--load', initial['checkpoint'], '--parts', '1144', '--part', '573',
                    '--materialize', '--output', 'seed', '--', '--status-output', 'one.json'],
                   check=True, stdout=subprocess.DEVNULL, timeout=30)
    seed = json.loads(Path('one.json').read_text())
    assert seed['frontier_levels'] == {'19': 1}
    common = ['--load', seed['checkpoint'], '--frontier-until', '20']
    quick = solve(*common, '--save', 'none', threads=1)
    assert quick['frontier_levels'] == {'20': 2252} and quick['choices'] == 2252

    # A one-row probe forces the eager check. Interrupt after the first
    # safe point, with the input partly consumed and some output ready.
    command = [exe, 'llsss', *common, '--frontier-lookahead', '1', '--checkpoint-seconds', '1',
               '--threads', '1', '--save', 'pause', '--status-output', 'stop.json']
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
        try:
            for line in proc.stdout:
                if 'checkpoint saved:' in line:
                    proc.send_signal(signal.SIGINT)
                    break
            output, _ = proc.communicate(timeout=60)
            assert proc.returncode == 130, (proc.returncode, output)
        finally:
            if proc.poll() is None:
                proc.kill()
    stop = json.loads(Path('stop.json').read_text())
    assert stop['reason'] == 'interrupted' and stop['frontier_goal'] == 20, stop
    levels = stop['frontier_levels']
    assert levels['19'] > 1 and 0 < levels['20'] < 2252, stop
    subprocess.run([exe, 'partition', '--load', stop['checkpoint'], '--parts', '3', '--materialize',
                    '--output', 'parts', '--', '--status-output', 'part-{name}.json'],
                   check=True, stdout=subprocess.DEVNULL, timeout=30)
    children = []
    for path in sorted(Path('.').glob('part-*.json')):
        part = json.loads(path.read_text())
        result = solve('--load', part['checkpoint'], '--save', 'none', '--frontier-until', '20', threads=8)
        assert result['reason'] == 'row_limit' and set(result['frontier_levels']) == {'20'}
        children.append(result)
    assert len(children) == 3 and sum(c['frontier_count'] for c in children) == 2252
    for key in ['choices', 'kept']:
        assert stop[key] + sum(c[key] for c in children) == 4504
    print('Mixed 20-bit frontier', levels, 'finished 2252 rows and 2252 probes')


def interrupts(n):
    rng = random.Random(911)
    options = highlife
    prior = 0
    for i in range(n+2):
        interrupt = 0 < i <= n
        workers = rng.choice((2, 4, 8, 12, 16)) if interrupt else 16
        limit = rng.choice((3, 5, 16)) if interrupt else 16
        cmd = [exe, 'llsss', *options, '--threads', str(workers), '--save', 'pause',
               '--max-memory', '160MiB' if not i else '2GiB', '--status-output', 'stop.json']
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                              env=dict(os.environ, OMP_THREAD_LIMIT=str(limit))) as proc:
            try:
                if interrupt:
                    for line in proc.stdout:
                        if 'row cycles:' in line:
                            time.sleep(rng.uniform(.13, .38))
                            proc.send_signal(signal.SIGINT)
                            break
                output, _ = proc.communicate(timeout=180)
                assert proc.returncode in (0, 130), (i, proc.returncode, output[-500:])
            finally:
                if proc.poll() is None:
                    proc.kill()
        result = json.loads(Path('stop.json').read_text())
        reason = result['reason']
        print(i, workers, limit, reason, result['choices'], result['kept'],
              len(result['frontier_levels']), flush=True)
        assert prior <= result['choices'] <= expected[0]
        prior = result['choices']
        if not i:
            assert reason == 'memory_cap'
        if reason == 'exhausted':
            assert (prior, result['kept']) == expected
            return
        assert reason == ('interrupted' if interrupt else 'memory_cap')
        options = ['--load', result['checkpoint']]
    raise AssertionError('last restart did not exhaust')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as work:
        os.chdir(work)
        if args.wide:
            wide()
        elif args.interrupts is None:
            check()
        elif args.interrupts >= 0:
            interrupts(args.interrupts)
        else:
            parser.error('--interrupts must be nonnegative')
