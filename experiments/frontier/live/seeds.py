"""Make ordinary single-job checkpoints for the two 24+40 experiments."""
import argparse
import hashlib
import json
import mmap
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from replay_policy import records
from check_replays import literal

seeds = {'A': '7986-54', 'B': '7927-243'}
word = struct.Struct('<Q')


def offset(data):
    # The v9 XNRF configuration is followed by the adaptive job list.
    i = data.find(b'XNRF', 0, 4096)
    assert i >= 0 and data[:16] == b'RLIFE-LLSSS-CP\0\1'
    assert data[i+20:i+29] == bytes(9)
    return i + 29 + 5*4 + 6*8


def checksum(data):
    value = 14695981039346656037
    for b in data:
        value = ((value ^ b)*1099511628211) & ((1 << 64)-1)
    return word.pack(value)


def replace(template, block):
    pos = offset(template)
    assert word.unpack_from(template, pos)[0] == 1
    end = pos + 16 + 8*word.unpack_from(template, pos+8)[0]
    data = template[:pos+8] + block + template[end:-8]
    return data + checksum(data)


def extract(source, template, tmp, number, index):
    """The source is optional. Verify the checked-in paths against its full records."""
    with source.open('rb') as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as data:
        assert hashlib.sha256(data).hexdigest() == '56b04a814bc7ee9cd147547047a317084bf8691be2f003db265c97403fa65eba'
        pos = offset(data) + 8
        for _ in range(number):
            start = pos
            pos += 8*(1 + word.unpack_from(data, pos)[0])
        tmp.write_bytes(replace(template, data[start:pos]))
    return list(records(tmp))[index]


def encode(path, bound, lists):
    values = [*path, *bound]
    for xs in lists:
        values.extend([len(xs)-1, *xs])
    words = [len(path), 1, (1 << 63) | len(bound) << 56]
    for i in range(0, len(values), 6):
        words.append(sum(x << (10*j) for j, x in enumerate(values[i:i+6])))
    return struct.pack(f'<{len(words)+1}Q', len(words), *words)


def create(binary, dest, source=None):
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        subprocess.run([binary.resolve(), 'llsss', '--adaptive-returns=frontier', '--rule', 'B36/S245',
                        '--symmetry', 'even', '3c8-w20', '--threads', '1', '--frontier-order', 'chronological',
                        '--frontier-step', '24', '--frontier-lookahead', '40', '--frontier-pairs', '0',
                        '--frontier-cache', '0', '--partials', 'none', '--frontier-until', '16',
                        '--status-output', 'stop.json'], cwd=tmp, check=True, stdout=subprocess.DEVNULL)
        template = Path(json.loads((tmp/'stop.json').read_text())['checkpoint']).read_bytes()
        for name, tag in seeds.items():
            seed = here.parent/'search-results/engine/late'/f'{tag}.txt'
            header, window, *rows = [tuple(map(int, line.split())) for line in seed.read_text().splitlines()]
            assert all(len(xs) == xs[0]+1 for xs in rows)
            bound, *lists = (xs[1:] for xs in rows)
            path = tuple(map(int, (here/f'{name}.rows').read_text().split()))
            assert path[-16:] == window and len(path) == header[2] == 1898
            assert path[:16] == (0,)*16 and path[16]
            for i in range(16, len(path)):
                assert literal(path[i-16], path[i-8], path[i]) == path[i-5]
            for j, xs in enumerate(lists):
                assert all(literal(path[j-16], path[j-8], x) == path[j-5] for x in xs)
            result = dest/f'{name}.frontier'
            result.write_bytes(replace(template, encode(path, bound, lists)))
            expected = (path, bound, tuple(lists))
            assert list(records(result)) == [expected]
            if source:
                assert extract(source, template, tmp/'check', *header[:2]) == expected


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--check-source', type=Path)
    args = parser.parse_args()
    create(args.binary, args.out, args.check_source)
