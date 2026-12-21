"""Time serial batches on a single machine and independently verify all completions."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
from time import perf_counter

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'boundary-relations'))
from montage import verify


cases = {
    'high12': ('B36/S23', 3, 7, 16, 'bg', 'exhausted'),
    'odd19': ('B36/S245', 2, 5, 12, 'odd', 'completion'),
    'odd17': ('B36/S245', 2, 5, 11, 'odd', 'exhausted'),
    'even18': ('B36/S245', 3, 8, 12, 'even', 'exhausted'),
    'even16': ('B36/S245', 3, 8, 11, 'even', 'exhausted'),
    'even14': ('B36/S245', 3, 8, 10, 'even', 'exhausted'),
    'life11': ('B3/S23', 2, 7, 8, 'odd', 'exhausted'),
}
wide = ['--frontier-step', '8', '--frontier-cache', '0']
modes = {
    'rows': [],
    'default': [],
    'wide': wide,
    'raw': wide + ['--frontier-lookahead', '0'],
    'irregular': wide + ['--frontier-order', 'irregular'],
    'cycle': wide + ['--frontier-order', 'cycle', '--frontier-lookahead', '0'],
    'cycle8': wide + ['--frontier-order', 'cycle', '--frontier-lookahead', '8'],
    'pairs': wide + ['--frontier-pairs', '16'],
    'pairs0': wide + ['--frontier-pairs', '0'],
    'step4': ['--frontier-cache', '0', '--frontier-step', '4', '--frontier-lookahead', '0'],
    'joint4': ['--frontier-cache', '0', '--frontier-step', '4', '--frontier-lookahead', '0', '--frontier-pairs', '0'],
    'joint8': wide + ['--frontier-lookahead', '0', '--frontier-pairs', '0'],
    'joint12': ['--frontier-cache', '0', '--frontier-step', '12', '--frontier-lookahead', '0', '--frontier-pairs', '0'],
    'step12': ['--frontier-cache', '0', '--frontier-step', '12', '--frontier-lookahead', '0'],
    'step16': ['--frontier-cache', '0', '--frontier-step', '16', '--frontier-lookahead', '0'],
    'probe24': ['--frontier-cache', '0', '--frontier-step', '16', '--frontier-lookahead', '24'],
}


def run(binary, directory, number, threads, case, mode, deadline):
    rule, k, p, width, edge, expected = cases[case]
    stem = f'{number:03d}-{case}-{mode}-{threads}'
    status, rle, log = (directory / (stem+ext) for ext in ['.json', '.rle', '.log'])
    engine = 'rows' if mode == 'rows' else 'frontier'
    args = [binary, 'llsss', '--adaptive-returns='+engine, '--threads', str(threads),
            '--rule', rule, '--left-edge', edge, f'{k}c{p}-f2b', f'@bg({width})',
            '--phase-timings', '--partials', 'none', '--partial-output', rle, '--status-output', status,
            '--max-memory', '6GiB', *modes[mode]]
    # Wait on the output pipe. Python's timed wait without a pipe may
    # round the process time up by 50 ms on shorter runs.
    start = perf_counter()
    process = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=deadline,
                             env=dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_THREAD_LIMIT=str(threads)))
    seconds = perf_counter()-start
    log.write_bytes(process.stdout)
    process.check_returncode()
    result = json.loads(status.read_text())
    if result['reason'] != expected:
        raise AssertionError((args, result))
    if expected == 'completion':
        verify(rle.read_text(), rule, k, p, width, edge, False, result['height'])
    info = dict(re.findall(r'(\w+)=([0-9]+)\b', log.read_text()))
    choices = result['choices']
    return [number, platform.machine(), threads, case, mode, round(seconds, 5), choices,
            round(choices/seconds/1e6, 3), result['kept'], result['deepest_prefix'],
            result['height'] if result['completion'] else '', round(result['max_rss_bytes']/2**20, 2),
            *(info.get(key, '') for key in ('peak', 'probes', 'duplicates', 'reordered', 'reused'))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--threads', type=int, default=16)
    parser.add_argument('--cases', nargs='+', choices=cases, default=['high12', 'odd19', 'even16'])
    parser.add_argument('--modes', nargs='+', choices=modes, default=['rows', 'default', 'wide', 'raw'])
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--timeout', type=int, default=300)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    n = 0
    with (args.output/'timings.csv').open('w') as stream:
        table = csv.writer(stream, lineterminator='\n')
        table.writerow('trial machine workers case mode seconds choices Mchoices_s kept deepest height RSS_MiB peak probes duplicates reordered reused'.split())
        for rep in range(args.repeats):
            shift = rep % len(args.modes)
            for case in args.cases:
                for mode in args.modes[shift:]+args.modes[:shift]:
                    n += 1
                    row = run(args.binary.resolve(), args.output, n, args.threads, case, mode, args.timeout)
                    table.writerow(row)
                    stream.flush()
                    print(*row, flush=True)


if __name__ == '__main__':
    main()
