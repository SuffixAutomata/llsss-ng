"""Compare period-nine Life exhaustions with the independent strip proof."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess


def check(binary, directory, threads, bits, jump, cutoff):
    # This verifier has its own Life rule, row tables and search.
    prover = directory / f'life-{jump}c9-{bits}'
    source = Path(__file__).resolve().parents[1] / 'adaptive' / 'verify_strip.cpp'
    subprocess.run([os.environ.get('CXX', 'g++'), '-O3', '-std=c++20', '-fopenmp',
                    '-DPERIOD=9', f'-DJUMP={jump}', f'-DWIDTH={bits}', source, '-o', prover], check=True)
    for edge, symmetry, width in [('bg', 'asymmetric', bits), ('odd', 'odd', 2*bits-1),
                                  ('even', 'even', 2*bits)]:
        path = prover.with_name(prover.name + '-' + edge)
        result = path.with_suffix('.json')
        args = [binary, 'llsss', '--rule', 'B3/S23', '--adaptive-returns=frontier',
                f'{jump}c9-w{width}', '--symmetry', symmetry, '--threads', str(threads),
                '--frontier-step', '9', '--frontier-lookahead', '9', '--frontier-cache', '0',
                '--max-memory', '3GiB', '--save', 'none', '--phase-timings', '--phase-progress',
                '--partials', 'none', '--status-output', result, '--partial-output', path.with_suffix('.rle')]
        with path.with_suffix('.log').open('w') as log:
            subprocess.run(args, stdout=log, stderr=subprocess.STDOUT, check=True)
        info = json.loads(result.read_text())
        if info['reason'] != 'exhausted' or not info['exhausted']:
            raise RuntimeError((path, info))
        proof = path.with_suffix('.proof')
        with proof.open('w') as output:
            subprocess.run([prover, edge, str(threads), str(cutoff)], stdout=output, check=True)
        last = proof.read_text().splitlines()[-1]
        match = re.fullmatch(rf'empty {edge} {bits} choices (\d+) kept (\d+) deepest (\d+) wall (\S+) s', last)
        if not match:
            raise RuntimeError((path, last))
        yield [jump, bits, edge, width, cutoff, info['choices'], info['kept'], info['deepest_prefix'],
               *(int(v) for v in match.groups()[:3])]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--threads', type=int, default=16)
    parser.add_argument('--cutoff', type=int, default=512)
    parser.add_argument('--bits', type=int, nargs='+', choices=range(6, 13), default=[6, 7],
                        help='free bits to check. Use --jump 4 for larger widths')
    parser.add_argument('--jump', type=int, nargs='+', choices=[1, 2, 4], default=[4, 2, 1])
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    with (args.output / 'life-nine.csv').open('w') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow('jump bits edge width cutoff choices kept deepest proof_choices proof_kept proof_deepest'.split())
        for bits in args.bits:
            for jump in args.jump:
                for row in check(args.binary.resolve(), args.output.resolve(), args.threads, bits, jump, args.cutoff):
                    writer.writerow(row)
                    stream.flush()
                    print(*row, flush=True)


if __name__ == '__main__':
    main()
