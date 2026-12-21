"""Compare delayed joins with complete initial-board enumeration on small strips."""
from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'boundary-relations'))
from physical_oracle import enumerate_boards
from montage import verify


def check(binary, root, count):
    def run(options):
        proc = subprocess.run([binary, 'llsss', '--threads', '1', '--partials', 'none',
                               '--partial-output', 'rows.rle', '--status-output', 'out.json', *options],
                              cwd=root, text=True, capture_output=True, timeout=60)
        if proc.returncode:
            raise RuntimeError((options, proc.returncode, proc.stdout, proc.stderr))
        return json.loads((root/'out.json').read_text())

    rng = Random(20261220)
    seen = Counter()
    boards = resumes = 0
    orders = ['chronological', 'projected', 'cycle', 'irregular']
    for i in range(count):
        k, p = [(2, 5), (3, 7), (3, 8), (4, 9)][i%4]
        bits = rng.choice((2, 3, 4))
        edge = rng.choice(['even', 'odd', 'bg'])
        width = bits + dict(odd=2, even=3, bg=4)[edge]
        phase = rng.randrange(1, p)
        # More than 4p free rows at the initial cut activates the test.
        # At four bits, stop just before this phase gains a fifth row.
        end = 8*p+(phase*k)%p if bits == 4 else (4+16//bits)*p
        w = rng.randrange(8*p+1, end+1)
        rule = ('B'+''.join(str(j) for j in range(2, 9) if j == 3 or not rng.randrange(3))
                +'/S'+''.join(str(j) for j in range(9) if rng.randrange(2)))
        n, hits = enumerate_boards(rule, k, p, False, width, edge, w, maximum=16, phase=phase)
        boards += 1 << n
        order = rng.choice(orders)
        options = ['--adaptive-returns=frontier', '--rule', rule, '--left-edge', edge,
                   f'{k}c{p}-f2b', f'@bg({width})', '--frontier-pairs', 'delayed',
                   '--frontier-step', str(rng.randint(1, 32)), '--frontier-lookahead', str(rng.randint(0, 64)),
                   '--frontier-cache', str(rng.choice((0, 8, 256))), '--frontier-order', order,
                   '--save', 'pause', '--savedir', 'snap', '--return-by', str(w)]
        if rng.randrange(2) == 0:
            result = run([*options, '--frontier-until', str(2*p+rng.randrange(1, 3))])
            if result['reason'] == 'row_limit':
                resumes += 1
                result = run(['--load', result['checkpoint'], '--frontier-order', rng.choice(orders)])
        else:
            result = run(options)
        if result['reason'] != ('completion' if hits else 'bounded'):
            raise AssertionError((i, result, options, hits))
        seen[p, result['completion']] += 1
        if result['completion']:
            verify((root/'rows.rle').read_text(), rule, k, p, width, edge, False, result['height'])
    print(count, 'searches,', boards, 'initial boards,', resumes, 'resumes')
    for p in (5, 7, 8, 9):
        print('period', p, 'completions', seen[p, True], 'bounded negatives', seen[p, False])


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('--count', type=int, default=1000)
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        check(args.binary.resolve(), Path(folder), args.count)
