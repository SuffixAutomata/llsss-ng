"""Verify individual B/S ships on the infinite plane and flatten all phases."""
from collections import Counter
from math import gcd
from pathlib import Path
import re


def read(file):
    lines = [s for s in Path(file).read_text().splitlines() if s.strip() and not s.startswith('#')]
    header = re.fullmatch(r'x\s*=\s*(\d+),\s*y\s*=\s*(\d+),\s*rule\s*=\s*(B[1-8]*/S[0-8]*)\s*', lines[0])
    if not header:
        raise ValueError(lines[0])
    w, h, rule = header.groups()
    text = ''.join(''.join(lines[1:]).split())
    if not re.fullmatch(r'(?:[1-9]?\d*[ob$])*!', text):
        raise ValueError('Invalid RLE data')
    x = y = 0
    cells = set()
    for count, symbol in re.findall(r'(\d*)([ob$])', text):
        n = int(count or 1)
        if symbol == '$':
            x = 0
            y += n
        else:
            if symbol == 'o':
                cells.update((x+i, y) for i in range(n))
            x += n
    if not cells or any(x >= int(w) or y >= int(h) for x, y in cells):
        raise ValueError('Empty pattern or invalid bounds')
    return rule, cells


def step(rule, cells):
    born, survive = [set(map(int, s[1:])) for s in rule.split('/')]
    counts = Counter((x+i, y+j) for x, y in cells for i in (-1, 0, 1) for j in (-1, 0, 1))
    return {c for c, n in counts.items() if (n-1 in survive if c in cells else n in born)}


def origin(cells):
    return min(x for x, _ in cells), min(y for _, y in cells)


def verify(rule, cells, k, p):
    if not 0 < k < p or gcd(k, p) != 1:
        raise ValueError('Expected coprime 0 < k < p')
    phases = []
    a, b = origin(cells)
    current = cells
    for t in range(1, p+1):
        phases.append(current)
        current = step(rule, current)
        if not current:
            raise ValueError('Extinction')
        x, y = origin(current)
        dx, dy = x-a, y-b
        if {(i+dx, j+dy) for i,j in cells} == current:
            break
    else:
        raise ValueError('No translated return')
    if t != p or dx or abs(dy) != k:
        raise ValueError(f'Found ({dx},{dy})c/{t}')
    left = min(i for phase in phases for i,j in phase)
    right = max(i for phase in phases for i,j in phase)
    w = right - left + 1
    mirror = all((left+right-i,j) in phase for phase in phases for i,j in phase)
    edge = ('odd' if w % 2 else 'even') if mirror else 'bg'
    center = left + (w//2 if mirror else 0)
    rows = Counter()
    for t, phase in enumerate(phases):
        for x,y in phase:
            if x >= center:
                rows[p*(y if dy < 0 else -y)+k*t] |= 1 << (x-center)
    return w, edge, dy, [rows[i] for i in range(min(rows), max(rows)+1)]


def export(path, out):
    rule, cells = read(path)
    match = re.search(r'-(\d*)c(\d+)-', path.name)
    k, p = int(match[1] or 1), int(match[2])
    w, edge, dy, rows = verify(rule, cells, k, p)
    bits = w if edge == 'bg' else (w+1)//2
    print(rule, k, p, edge, bits, file=out)
    print(*rows, file=out)
    return [path.stem, rule, k, p, edge, bits, dy, w, len(rows), len(cells)]


if __name__ == '__main__':
    import csv
    import sys
    directory = Path(sys.argv[1])
    directory.mkdir(parents=True, exist_ok=True)
    with (directory/'cases.csv').open('w') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow('case rule k p edge bits dy width span population'.split())
        for path in sorted(Path(__file__).with_name('ships').glob('*.rle')):
            with (directory/(path.stem+'.rows')).open('w') as out:
                writer.writerow(export(path, out))
