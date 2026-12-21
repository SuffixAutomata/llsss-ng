"""Replay the same even-20 checkpoint blocks under several local decisions.

Use a complete B36/S245 3c/8 even width 20 cut. Every mode runs on a
fresh copy of the same inputs, followed by a common projected step.
The timings are solver times for completed rounds, excluding checkpoint
I/O. History comparisons include every row, ignoring output order.
"""
import argparse
from collections import Counter
import csv
import json
import mmap
from pathlib import Path
import re
import struct
import subprocess
from tempfile import TemporaryDirectory


MODES = {
    'projected': ('projected', 'auto'),
    'chronological': ('chronological', 'auto'),
    'irregular': ('irregular', 'auto'),
    'cycle': ('cycle', 'auto'),
    'full': ('projected', '0'),
    'carry': ('projected', '16'),
}


def records(checkpoint, *, free_bits=10, domain_count=5):
    """Read histories, bounds and explicit domains at a completed narrow cut."""
    if not 1 <= free_bits <= 15:
        raise ValueError('use an explicit narrow checkpoint')
    packed = max(8, free_bits) if free_bits <= 10 else 12 if free_bits <= 12 else 16
    block = struct.Struct('<3Q')
    word = struct.Struct('<Q')
    with checkpoint.open('rb') as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as data:
        pos = data.find(b'XNRF') + 4
        if pos < 4:
            raise ValueError('expected the current packed frontier format')
        _, _, goal, limit, probes, terminal = struct.unpack_from('<IIQIIB', data, pos)
        assert not any((limit, probes, terminal))
        pos += struct.calcsize('<IIQIIB') + 5*4 + 6*8
        count, = word.unpack_from(data, pos)
        pos += 8
        for _ in range(count):
            size, h, entries = block.unpack_from(data, pos)
            if goal and goal != h:
                raise ValueError('expected a finished round')
            end = pos + 8*(size+1)
            pos += block.size
            previous = ()
            for _ in range(entries):
                header, = word.unpack_from(data, pos)
                bits = packed if header >> 63 else 16
                per = 64 // bits
                shared = header & ((1 << 56)-1)
                assert shared < h and shared <= len(previous)
                pos += 8

                def read(j):
                    return (word.unpack_from(data, pos+8*(j//per))[0] >> (bits*(j%per))) & ((1 << bits)-1)

                previous = previous[:shared] + tuple(read(i) for i in range(h-shared))
                j = h-shared
                bound = tuple(read(j+i) for i in range((header >> 56) & 127))
                j += len(bound)
                domains = []
                for _ in range(domain_count):
                    length = read(j)+(bits != 16)
                    assert 1 <= length <= 1 << free_bits
                    domains.append(tuple(read(j+1+i) for i in range(length)))
                    j += length+1
                pos += 8*((j+per-1)//per)
                yield previous, bound, tuple(domains)
            assert pos == end


def run(args, root, tag, command):
    status = root/(tag+'.json')
    proc = subprocess.run([args.binary, *command, '--status-output', status], cwd=root,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=args.timeout)
    if proc.returncode:
        raise RuntimeError((command, proc.returncode, proc.stdout[-1000:]))
    return json.loads(status.read_text()), proc.stdout


def advance(args, root, tag, seed, mode, probe):
    order, pairs = MODES[mode]
    h = seed['frontier_height']
    result, output = run(args, root, tag, [
        'llsss', '--load', seed['checkpoint'], '--frontier-until', str(h+args.step),
        '--frontier-step', str(args.step), '--frontier-order', order, '--frontier-pairs', pairs,
        '--frontier-cache', '0', '--frontier-lookahead', str(probe), '--phase-progress', '--phase-timings',
        '--threads', '1', '--save', 'pause', '--savedir', tag, '--search-name', tag,
        '--partials', 'none', '--partial-output', 'unused.rle', '--max-memory', '1GiB'])
    if not re.search('geom=3c8-w20 .*rule=B36/S245 .*left_edge=even ', output):
        raise ValueError('expected 3c/8 even width 20 in B36/S245')
    if result['reason'] not in ('row_limit', 'exhausted'):
        raise RuntimeError((tag, result))

    def stats(prefix):
        line, = [s for s in output.splitlines() if s.startswith(prefix)]
        return dict(re.findall(r'(\w+)=(\S+)', line))
    layer = stats('frontier depth=')
    assert int(layer['depth']) == h+args.step
    total = stats('frontier rounds=')
    work = stats('row-cycle jobs=')
    row = [layer[k] for k in ('choices', 'probes', 'generated', 'out', 'bytes', 'seconds')]
    return result, [*row, total['capped'], total['reused'], work['reordered']]


def partition(args, root, part):
    if args.checkpoint.is_dir():
        path = args.checkpoint / f'{args.parts}-{part}.frontier'
        depths = Counter(len(history) for history, _, _ in records(path))
        if len(depths) != 1:
            raise ValueError('use a completed breadth layer')
        h, n = next(iter(depths.items()))
        return dict(checkpoint=str(path), frontier_height=h, frontier_count=n)
    seed, _ = run(args, root, 'input', ['partition', '--load', args.checkpoint,
                         '--materialize', '--parts', str(args.parts), '--part', str(part),
                         '--output', 'parts', '--'])
    if 'frontier_goal' in seed or len(seed['frontier_levels']) != 1:
        raise ValueError('use a completed breadth layer')
    if getattr(args, 'archive', None):
        args.archive.mkdir(parents=True, exist_ok=True)
        with (args.archive / f'{args.parts}-{part}.frontier').open('xb') as stream:
            stream.write(Path(seed['checkpoint']).read_bytes())
    return seed


def replay(args, part, writer, stream):
    with TemporaryDirectory() as folder:
        root = Path(folder)
        seed = partition(args, root, part)
        expected = None
        expected_states = None
        for rep in range(args.repeats):
            order = list(MODES)
            if rep % 2:
                order.reverse()
            for mode in order:
                first, a = advance(args, root, 'first', seed, mode, args.probe)
                if first['frontier_count']:
                    final, b = advance(args, root, 'last', first, 'projected', args.follow)
                else:
                    final, b = first, [0]*len(a)
                states = Counter(records(Path(final['checkpoint']))) if final['frontier_count'] else Counter()
                paths = Counter(path for path, _, _ in states.elements())
                assert sum(paths.values()) == final['frontier_count']
                if expected is None:
                    expected = paths
                    expected_states = states
                missing = sum((expected-paths).values())
                extra = sum((paths-expected).values())
                row = [part, rep+1, seed['frontier_height'], seed['frontier_count'], mode, args.step,
                       args.probe, args.follow, *a, *b, missing, extra,
                       sum((expected_states-states).values()), sum((states-expected_states).values())]
                writer.writerow(row)
                stream.flush()
                print(*row, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--parts', type=int, default=512)
    parser.add_argument('--part', type=int, nargs='+', default=[197])
    parser.add_argument('--repeats', type=int, default=2)
    parser.add_argument('--step', type=int, default=16)
    parser.add_argument('--probe', type=int, default=16)
    parser.add_argument('--follow', type=int, default=40)
    parser.add_argument('--timeout', type=int, default=300)
    parser.add_argument('--archive', type=Path, help='save the small materialized input checkpoints here')
    args = parser.parse_args()
    args.binary, args.checkpoint = args.binary.resolve(), args.checkpoint.resolve()
    with args.output.open('x') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        metrics = 'choices probes generated out bytes seconds capped reused reordered'.split()
        writer.writerow(['part', 'rep', 'depth', 'input', 'mode', 'step', 'probe', 'follow',
                         *metrics, *['next_'+k for k in metrics], 'missing', 'extra',
                         'missing_state', 'extra_state'])
        for part in args.part:
            replay(args, part, writer, stream)


if __name__ == '__main__':
    main()
