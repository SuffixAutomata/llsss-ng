"""Check record partials and completions in a coprime orthogonal B/S search.

Use the full-width search token KcP-wD and specify the same symmetry
as on the command line. A partial need only evolve correctly wherever
the whole input neighborhood is already known. No lower bound or
exhaustion follows from any individual record.
"""
import argparse
from itertools import groupby
from math import gcd
from pathlib import Path
import re
import sys

from ships import origin, read, step, verify

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'boundary-relations'))
from montage import recover


def blocks(path):
    block = []
    with path.open() as stream:
        for line in stream:
            if line.startswith('#C llsss '):
                if block:
                    raise ValueError('unfinished record before next header')
                block.append(line)
            elif block:
                block.append(line)
                if line.rstrip().endswith('!'):
                    yield ''.join(block)
                    block.clear()
    if block:
        raise ValueError('incomplete trailing record')


def check(text, rule, symmetry):
    header = re.fullmatch(r'#C llsss (partial|completion) height=(\d+) geometry=(\d*)c(\d+)-w(\d+)',
                          text.splitlines()[0])
    if not header:
        raise ValueError('expected a coprime KcP-wD record')
    kind = header[1]
    h, k, p, width = int(header[2]), int(header[3] or 1), int(header[4]), int(header[5])
    if not (0 < k < p and gcd(k, p) == 1):
        raise ValueError('unsupported speed')
    if symmetry != 'asymmetric' and (width % 2 != (symmetry == 'odd')):
        raise ValueError('width and symmetry disagree')
    # Physical coordinates of the free and reflected columns, before
    # adding the fixed background columns used in the printed montage.
    lo = 2 if symmetry == 'asymmetric' else -(width//2) + (symmetry == 'even')
    hi = lo+width-1
    left = 'bg' if symmetry == 'asymmetric' else symmetry
    phases = recover(text, rule, k, p, hi+3, left, False, h)
    rows = [0]*h
    for t, cells in enumerate(phases):
        for x, y in cells:
            u = p*y+k*t
            if not (lo <= x <= hi and 2*p <= u < h):
                raise ValueError(('activity outside strip', t, x, y))
            if left != 'bg' and (lo+hi-x, y) not in cells:
                raise ValueError(('asymmetry', t, x, y))
            rows[u] |= 1 << (x-lo)
        following = phases[t+1] if t+1 < p else {(x, y-k) for x, y in phases[0]}
        mismatch = step(rule, cells) ^ following
        for x, y in mismatch:
            if kind == 'completion' or p*y+k*t+p < h:
                raise ValueError(('bad evolution', h, t, x, y))
    if len(rows) <= 2*p or not rows[2*p]:
        raise ValueError('missing initial activity')
    if kind == 'completion' and any(rows[-2*p:]):
        raise ValueError('missing blank tail')
    return kind, h, k, p, phases, rows


def encode(cells, rule):
    left, top = origin(cells)
    width = max(x for x, _ in cells)-left+1
    height = max(y for _, y in cells)-top+1
    lines = [''.join('o' if (x,y) in cells else 'b' for x in range(left, left+width)).rstrip('b')
             for y in range(top, top+height)]
    rle = [f'x = {width}, y = {height}, rule = {rule}']
    line = ''
    for c, group in groupby('$'.join(lines)+'!'):
        length = sum(1 for _ in group)
        token = (str(length) if length > 1 else '')+c
        if len(line)+len(token) > 70:
            rle.append(line)
            line = ''
        line += token
    return '\n'.join([*rle, line, ''])


def audit(path, rule, symmetry, longest=None, phase=None, reference=None):
    depth, partial, complete = 0, None, 0
    count = 0
    for text in blocks(path):
        kind, h, k, p, phases, rows = check(text, rule, symmetry)
        if kind == 'partial':
            count += 1
            if h > depth:
                depth, partial = h, text
                windows = {tuple(rows[i:i+2*p]) for i in range(h-2*p+1)}
                repeated = h-2*p+1-len(windows)
            continue
        complete += 1
        cells = min(phases, key=len)
        width, edge, dy, active = verify(rule, cells, k, p)
        if dy != -k:
            raise ValueError('wrong displacement')
        print(f'completion at {h}, active span {len(active)}, {edge} width {width}, populations',
              *map(len, phases))
        if reference:
            expected_rule, expected = read(reference)
            if rule != expected_rule:
                raise ValueError('the reference uses another rule')
            w, mirror, _, target = verify(rule, expected, k, p)
            if (width, edge, active) != (w, mirror, target):
                raise ValueError('the unrolled return differs from the reference')
            print(f'All {len(active)} active-span rows match {reference}')
        if phase:
            if complete != 1:
                raise ValueError('expected one completion for phase export')
            phase.write_text(encode(cells, rule))
            if verify(*read(phase), k, p)[3] != active:
                raise ValueError('RLE did not round trip')
    if not count and not complete:
        raise ValueError('no records')
    if partial:
        print(f'{count} partials, deepest {depth}, repeated windows on longest path {repeated}')
        if longest:
            longest.write_text(partial)
    if (longest and not partial) or ((phase or reference) and not complete):
        raise ValueError('requested record type absent')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', type=Path)
    parser.add_argument('--rule', required=True)
    parser.add_argument('--symmetry', required=True, choices=['asymmetric', 'odd', 'even'])
    parser.add_argument('--longest', type=Path, help='write the longest partial montage')
    parser.add_argument('--phase', type=Path, help='write one ordinary RLE phase of a completion')
    parser.add_argument('--reference', type=Path, help='compare each completion to an ordinary ship RLE')
    args = parser.parse_args()
    audit(args.file, args.rule, args.symmetry, args.longest, args.phase, args.reference)
