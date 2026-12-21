"""Check the lower-row policy across all one-entry neighbors of two rules.

The motion is 4c/9 at odd width 15. Do not toggle B0 or B1. Switch
every run to the same policy after h = 54. Compare all surviving
histories, domains and lower bounds at h = 72 or exhaustion.
"""
import argparse
from collections import Counter
import csv
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from replay_joins import FIELDS, advance
from replay_policy import records


def neighbors(birth, survival):
    for side in (0, 1):
        for n in range(0 if side else 2, 9):
            counts = [set(birth), set(survival)]
            counts[side] ^= {str(n)}
            yield 'B'+''.join(sorted(counts[0]))+'/S'+''.join(sorted(counts[1]))


def measure(args, rule, mode):
    with TemporaryDirectory() as folder:
        root = Path(folder)
        params = dict(rule=rule, width=15, probe=18)
        result, first = advance(args, root, None, 54, mode, 'trial', **params)
        second = ['']*len(FIELDS)
        if result['frontier_count']:
            result, second = advance(args, root, result, 72, 'auto', 'common', **params)
        states = Counter()
        if result['frontier_count']:
            states.update(records(Path(result['checkpoint']), free_bits=8))
        assert sum(states.values()) == result['frontier_count']
        paths = Counter(path for path, _, _ in states.elements())
        assert all(len(path) == 72 for path in paths)
        return first+second, states, paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--timeout', type=int, default=300)
    parser.add_argument('--repeats', type=int, default=2)
    parser.add_argument('--rule', nargs='+')
    parser.add_argument('--compare', nargs='+', default=['scaled'], choices=['scaled', 'delayed'])
    args = parser.parse_args()
    args.binary = args.binary.resolve()
    rules = sorted(set(neighbors('3', '23')) | set(neighbors('36', '245')))
    Random(2026).shuffle(rules)
    with args.output.open('x') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['rule', 'rep', 'mode', *FIELDS, *['next_'+k for k in FIELDS],
                         'missing', 'extra', 'missing_state', 'extra_state'])
        for i, rule in enumerate(args.rule or rules):
            for rep in range(1, args.repeats+1):
                modes = ['auto', *dict.fromkeys(args.compare)]
                if (i+rep)%2 == 0:
                    modes.reverse()
                runs = {mode: measure(args, rule, mode) for mode in modes}
                _, baseline, paths = runs['auto']
                for mode, (vals, current, actual) in runs.items():
                    row = [rule, rep, mode, *vals, sum((paths-actual).values()),
                           sum((actual-paths).values()), sum((baseline-current).values()),
                           sum((current-baseline).values())]
                    writer.writerow(row)
                    out.flush()
                    print(*row, flush=True)
                del runs, baseline, paths, current, actual


if __name__ == '__main__':
    main()
