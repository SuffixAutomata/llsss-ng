"""Check every history in the first two 2c/9 HighLife breadth layers at h=20."""
import argparse
import mmap
from pathlib import Path
import struct


def allowed(bits):
    # F(0,0,v) is the AND of consecutive triples. At each of the
    # first two positions x must be such an image, and F(0,0,x) = 0.
    def image(v):
        return v & (v << 1) & (v >> 1)
    return sorted({image(v) for v in range(1 << bits) if not image(image(v))})


def records(path, domains, bound=0):
    """Read a complete, unprobed 16–20 bit cut, skipping the domain lists.

    Block numbers are one-based, like partition --part. Each history
    is a tuple so the reader can share its prefix with the next one.
    """
    block = struct.Struct('<3Q')
    word = struct.Struct('<Q')
    def entry(j):
        packed, = word.unpack_from(data, pos + 8*(j//3))
        return (packed >> (21*(j%3))) & 0x1fffff
    with path.open('rb') as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as data:
        pos = data.find(b'XNRF') + 4
        if pos < 4:
            raise ValueError('expected a packed frontier checkpoint')
        # Pair policy, probe depth, pending goal, finite settings.
        _, probe, goal, limit, probes, terminal = struct.unpack_from('<IIQIIB', data, pos)
        assert limit == bound and not any((probe, goal, probes, terminal))
        # Five boundary settings, then six 64-bit progress counters.
        pos += struct.calcsize('<IIQIIB') + 5*4 + 6*8
        count, = struct.unpack_from('<Q', data, pos)
        pos += 8
        for index in range(1, count+1):
            size, depth, number = block.unpack_from(data, pos)
            end = pos + 8*(size+1)
            assert number
            pos += block.size
            previous = ()
            for i in range(number):
                header, = word.unpack_from(data, pos)
                pos += word.size
                shared = header ^ (1 << 63)
                assert shared < depth and shared <= len(previous)
                j = depth-shared
                previous = previous[:shared] + tuple(entry(k) for k in range(j))
                yield index, previous
                for _ in range(domains):
                    length = entry(j)
                    j += 1 if length == 1 << 20 else length+2
                pos += 8*((j+2)//3)
            assert pos == end


def check(path, bits):
    values = allowed(bits)
    index = {x: i for i, x in enumerate(values)}
    reverse = {x: int(f'{x:0{bits}b}'[::-1], 2) for x in values}
    # The first row must be nonzero. If it is invariant under
    # reflection, choose the canonical orientation on the second.
    all_y = bytes([1])*len(values)
    half = bytes(y <= reverse[y] for y in values)
    remaining = {x: bytearray(all_y if x < reverse[x] else half)
                 for x in values if x and x <= reverse[x]}
    pairs = sum(map(sum, remaining.values()))
    count = 0
    for _, history in records(path, 7):
        assert len(history) == 20 and history[:18] == (0,)*18
        x, y = history[-2:]
        if x not in remaining or y not in index or not remaining[x][index[y]]:
            raise ValueError(f'unexpected or duplicate pair {x}, {y}')
        remaining[x][index[y]] = 0
        count += 1
    if count != pairs:
        raise ValueError(f'expected {pairs} pairs, read {count}')
    print(f'{bits} bits, {len(values)} values, {len(remaining)} nonempty first rows, {count} distinct pairs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bits', type=int, choices=range(16, 21))
    parser.add_argument('checkpoint', type=Path)
    args = parser.parse_args()
    check(args.checkpoint, args.bits)
