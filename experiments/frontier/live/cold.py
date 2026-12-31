"""Time real checkpoint I/O, partitioning and independent restoration."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
from measure import run, write
from seeds import here


def inputs():
    reference = here.parent/'fragments'
    manifest = {path: digest for digest, path in
                (line.split(maxsplit=1) for line in (reference/'INPUTS.sha256').read_text().splitlines())}
    for line in (reference/'sources.tsv').read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        series, tag, *_, path = line.split()
        file = Path('build/wave')/path
        yield f'{series}-{tag}', file, manifest[str(file)]


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def blocks(path):
    # Don't lift the high-water RSS inherited by later solver processes
    # by mapping both checkpoint files in the measuring process.
    with path.open('rb') as stream:
        data = stream.read(4096)
        marker = max(data.find(tag, 0, 4096) for tag in (b'XNRF', b'YNRF'))
        assert marker > 0 and data[marker+28] == 0
        pos = marker + 29 + 5*4 + 6*8
        n, = struct.unpack_from('<Q', data, pos)
        stream.seek(pos+8)
        for _ in range(n):
            header = stream.read(24)
            words, height, count = struct.unpack('<3Q', header)
            assert words > 2 and count > 0 and height > 0
            payload = stream.read((words-2)*8)
            assert len(payload) == (words-2)*8
            yield header+payload


def compare(parent, children):
    # Whole block equality checks order, multiplicity, lower bounds,
    # mixed depths and the raw bytes of every compressed frame.
    original = blocks(parent)
    for child in children:
        for data in blocks(child):
            assert data == next(original)
    assert next(original, None) is None


def measure(args, tag, source, dest, rep, rows):
    def record(stage, storage, info, rss, size):
        row = dict(case=tag, rep=rep, stage=stage, storage=storage,
                   bytes=size, peak_rss=rss, **{k: info[k] for k in ('wall', 'user', 'system')})
        rows.append(row)
        print(*row.values(), flush=True)

    def copy(stage, mode, parent, save=True):
        info = run(args.binary, dest/(stage+'-'+mode),
                   ['llsss', '--load', parent, '--frontier-until', 1, '--threads', 1,
                    '--partials', 'none', '--partial-output', 'none.rle', '--search-name', 'cold',
                    '--save', 'pause' if save else 'none', '--frontier-storage', mode])
        assert info['reason'] == 'row_limit'
        output = Path(info['checkpoint']) if save else parent
        record(stage, mode, info, info['max_rss_bytes'], output.stat().st_size)
        return output

    def split(mode, parent, previous=False):
        # Each child records its destination path. Use equal-length
        # paths so the labels themselves cannot change the byte totals.
        folder = dest/('split-prior' if previous else 'split-'+mode.ljust(5, '1'))
        info = run(args.original if previous else args.binary, folder,
                   ['partition', '--load', parent, '--materialize', '--parts', args.parts,
                    '--output', 'parts', '--', '--status-output', '{name}.json',
                    '--partial-output', '{name}.rle'], status=None)
        parts = [json.loads((folder/f'cold-{i+1}.json').read_text()) for i in range(args.parts)]
        children = [Path(p['checkpoint']) for p in parts]
        record('previous' if previous else 'partition', mode, info, max(p['max_rss_bytes'] for p in parts),
               sum(p.stat().st_size for p in children))
        compare(parent, children)
        return children

    order = ['plain', 'zstd'] if rep % 2 else ['zstd', 'plain']
    copies = {mode: copy('save', mode, source) for mode in order}
    compare(source, [copies['plain']])
    if args.original and rep % 2:
        split('plain', copies['plain'], True)
    for mode in order:
        copy('load', mode, copies[mode], False)
        split(mode, copies[mode])
    if args.original and not rep % 2:
        split('plain', copies['plain'], True)
    if args.original:
        totals = [r['bytes'] for r in rows if r['case'] == tag and r['rep'] == rep
                  and r['stage'] in ('previous', 'partition') and r['storage'] == 'plain']
        assert len(totals) == 2 and totals[0] == totals[1]
    plain = copy('restore', 'plain', copies['zstd'])
    assert digest(plain) == digest(copies['plain'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--original', type=Path, help='also partition the identical plain save with the old solver')
    parser.add_argument('--parts', type=int, default=4)
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--cases', nargs='+', default=['E20-h1874', 'O25-h28'])
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    rows = []
    selected = [(tag, path, expected) for tag, path, expected in inputs() if tag in args.cases]
    assert len(selected) == len(args.cases)
    for tag, path, expected in selected:
        assert digest(path) == expected
        for rep in range(1, args.repeats+1):
            with TemporaryDirectory(dir=args.out) as temp:
                measure(args, tag, path.resolve(), Path(temp), rep, rows)
            write(args.out/'cold.csv', rows)


if __name__ == '__main__':
    main()
