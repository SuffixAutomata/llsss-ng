"""Compare mixed checkpoint and search options against a pre-change executable."""
import argparse
from collections import Counter
from pathlib import Path
import random
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
from measure import run
from search import Case


def small_cases():
    rng = random.Random(23683)
    rules = ['B36/S245', 'B3/S23', 'B346/S125678', 'B268/S345678', 'B34678/S025678',
             'B36/S23', 'B24/S024', 'B3678/S34678']
    for _ in range(16):
        birth = ''.join(str(i) for i in range(2, 9) if i == 3 or rng.randrange(3) == 0)
        survival = ''.join(str(i) for i in range(9) if rng.randrange(2))
        rules.append(f'B{birth}/S{survival}')
    widths = {'odd': 9, 'even': 10, 'asymmetric': 5}
    for k, p in [(2, 5), (3, 7), (3, 8), (4, 9)]:
        for j, rule in enumerate(rules):
            edge = list(widths)[(j+p) % 3]
            yield Case(rule, k, p, edge, widths[edge], 10*p+3)
    for h in (62, 63, 64):
        yield Case('B346/S125678', 3, 7, 'odd', 7, h)
    yield Case('B34678/S025678', 2, 5, 'odd', 13, 130)


def compare(binary, original, folder, i, case, totals):
    def solve(name, exe, args):
        result = run(exe, folder/name, ['llsss', *args, '--partials', 'none', '--partial-output', 'ship.rle',
                     '--max-memory', '1GiB', '--phase-timings', '--save', 'pause', '--savedir', 'saves'])
        if result['reason'] != 'row_limit':
            case.check(result, folder/name)
        return result

    common = ['--adaptive-returns=frontier', case.geometry, '--rule', case.rule, '--symmetry', case.edge,
              '--return-by', case.limit, '--threads', 1, '--frontier-step', 8, '--frontier-cache', 0,
              '--frontier-order', 'chronological']
    control = solve('original', original, [*common, '--frontier-lookahead', 5])
    answer = control['reason']
    assert answer in ('bounded', 'completion')
    totals[answer] += 1
    stage = solve('stage', binary, [*common, '--frontier-storage', 'zstd', '--frontier-until', 3*case.p,
                  '--frontier-pairs', 'selective', '--frontier-lookahead', 0])
    if stage['reason'] != 'row_limit':
        assert stage['reason'] == answer, case
        totals['comparisons'] += 1
        return
    totals['restarts'] += 1
    alternative = ('cycle', 'projected', 'irregular')[i % 3]
    for mode, order in [('grid', 'chronological'), ('cutoff', 'chronological'), ('off', alternative)]:
        result = solve(mode, binary, ['--load', stage['checkpoint'], '--frontier-rebuild', 'intersect',
                       '--frontier-pass', mode, '--frontier-order', order, '--frontier-min-product', 1,
                       '--frontier-points', 2**(i % 6), '--frontier-turn', (1, 17, 64, 4096)[i % 4],
                       '--frontier-lookahead', 8, '--threads', 2])
        assert result['reason'] == answer, (case, mode, answer, result['reason'])
        totals['comparisons'] += 1


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path, help='current executable with Zstandard support')
    parser.add_argument('original', type=Path, help='pre-change executable')
    args = parser.parse_args()
    totals = Counter()
    for i, case in enumerate(small_cases()):
        with TemporaryDirectory() as root:
            compare(args.binary, args.original, Path(root), i, case, totals)
    print(dict(totals))
