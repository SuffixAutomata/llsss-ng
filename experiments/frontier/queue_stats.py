"""Read one frontier checkpoint with the instrumented solver and emit window counts."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from collections import Counter

from ships import read, verify

DEFAULT = Path(__file__).resolve().parents[2]/'build/valley/rlife'
FIELDS = 'depth total unique kind size distinct left right product exact entries'.split()
HISTORY = 'depth records descendants prefixes largest windows earlier loops tip_earlier tip_loops'.split()


def trajectory(path):
    speed = re.search(r'-(\d*)c(\d+)-w', path.name)
    if not speed:
        raise ValueError('Expected a ship filename containing -KcP-w')
    k, p = int(speed[1] or 1), int(speed[2])
    rule, cells = read(path)
    width, edge, _, active = verify(rule, cells, k, p)
    if edge == 'bg':
        reflected = [int(f'{v:0{width}b}'[::-1], 2) for v in active]
        active = min(active, reflected)
    return k, p, rule, width, edge, [0]*(2*p) + active + [0]*(2*p)


def analyze(binary, checkpoint, lineage=False, reference=None):
    # A load with a depth below the first active row performs no expansion.
    # The ordinary checkpoint reader checks the checksum and search geometry.
    with tempfile.TemporaryDirectory() as d:
        command = [binary.resolve(), 'llsss', '--load', checkpoint.resolve(), '--threads', '1',
                   '--frontier-until', '1', '--save', 'none', '--partials', 'none',
                   '--status-output', 'status.json', '--partial-output', 'output.rle']
        env = os.environ.copy()
        for option in ['WINDOWS', 'LINEAGE', 'REFERENCE']:
            env.pop('RLIFE_FRONTIER_' + option, None)
        env['RLIFE_FRONTIER_' + ('LINEAGE' if lineage else 'WINDOWS')] = '1'
        if reference:
            if not lineage:
                raise ValueError('Reference comparison requires --lineage')
            k, p, rule, width, edge, path = trajectory(reference)
            (Path(d)/'reference').write_text(' '.join(map(str, path))+'\n')
            env['RLIFE_FRONTIER_REFERENCE'] = 'reference'
        result = subprocess.run(command, cwd=d, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if result.returncode:
            raise RuntimeError(result.stdout[-2000:])
        if reference:
            speed = f'{k if k != 1 else "1?"}c{p}-w{width}'
            if not re.search(rf'rlife: geom={speed} .*rule={re.escape(rule)} .*left_edge={edge} ', result.stdout):
                raise ValueError('Reference must have the same rule, speed, full width and symmetry')
        status = json.loads((Path(d)/'status.json').read_text())
    if status['reason'] != 'row_limit':
        raise RuntimeError('Expected a saved frontier with positive depth')
    output = []
    levels = {}
    lengths = Counter()
    remaining = status['frontier_count']
    matched = remaining
    tag = 'lineage,' if lineage else 'window,'
    for line in result.stdout.splitlines():
        if not line.startswith(tag):
            continue
        values = line.split(',')[1:]
        if lineage:
            if len(values) != len(HISTORY)+int(bool(reference)):
                raise ValueError('Unexpected history output. Rebuild the instrumented solver.')
            h, n, active, unique, peak, windows, older, loops, hit, loop = map(int, values[:len(HISTORY)])
            assert 1 <= peak <= active == remaining and 1 <= unique <= active
            assert 0 <= older <= windows <= unique and 0 <= loops <= unique
            assert 0 <= loop <= hit <= n <= active
            if reference:
                assert 0 <= int(values[-1]) <= min(peak, matched)
                matched = int(values[-1])
            if n:
                levels[str(h)] = n
            remaining -= n
            output.append(values)
            continue
        assert len(values) == len(FIELDS), line
        row = dict(zip(FIELDS, values))
        h, n, unique, size, distinct = (int(row[k]) for k in ('depth', 'total', 'unique', 'size', 'distinct'))
        assert 1 <= distinct <= unique <= n
        assert levels.setdefault(str(h), n) == n
        if row['kind'] == 'rows':
            assert size == lengths[h]+1
            lengths[h] = size
        else:
            assert row['kind'] == 'separator'
            assert 0 < int(row['entries']) <= unique <= int(row['product'])
            assert int(row['exact']) <= unique
        output.append(values)
    if levels != status['frontier_levels'] or (lineage and remaining):
        raise RuntimeError('Missing window counts. Use the executable built by build-valley.sh.')
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('--binary', type=Path, default=DEFAULT)
    parser.add_argument('--lineage', action='store_true',
                        help='compare all ancestor windows, including between cuts. May need substantial RAM')
    parser.add_argument('--reference', type=Path,
                        help='with --lineage, count records matching a coprime reference RLE at each depth')
    args = parser.parse_args()
    rows = analyze(args.binary, args.checkpoint, args.lineage, args.reference)
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HISTORY + (['reference'] if args.reference else []) if args.lineage else FIELDS)
    writer.writerows(rows)


if __name__ == '__main__':
    main()
