"""Check differences between saved queues against the literal even-20 cell rule."""
from collections import defaultdict
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from active import collect, modes, trajectory
from measure import read, write
from seeds import here, literal, records, seeds


def question(length, window, states):
    values = [length, *window, len(states)]
    for bound, lists in states:
        assert len(bound) <= length and len(lists) == 5
        for rows in (bound, *lists):
            values.extend((len(rows), *rows))
    return (' '.join(map(str, values))+'\n').encode()


def controls(binary, ship):
    # A lower bound equal to the whole observed extension admits it.
    # Raising only its last entry must create exactly one difference.
    for cut in (1922, 1923):
        tail = ship[cut:1980]
        assert tail[-1] < 1023
        lists = tuple((v,) for v in tail[:5])
        higher = (*tail[:-1], tail[-1]+1)
        altered = (*lists[:4], (tail[4] ^ 1,))
        tests = [[(tail, lists), (higher, lists)],
                 [(tail, lists), (tail, altered)],
                 [((), lists), ((0,), lists)]]
        inputs = b''.join(question(len(tail), ship[cut-16:cut], t) for t in tests)
        out = subprocess.run([binary, '--compare'], input=inputs, stdout=subprocess.PIPE, check=True)
        for i, line in zip(range(3), out.stdout.splitlines(), strict=True):
            visits, found, *extension = map(int, line.split())
            assert visits and found == (i < 2)
            if i == 0:
                assert tuple(extension) == tail
            if found:
                path = ship[:cut]+tuple(extension)
                assert len(path) == 1980
                for j in range(cut, len(path)):
                    assert literal(path[j-16], path[j-8], path[j]) == path[j-5]
                membership = [tuple(extension[:len(b)]) >= b and all(v in xs for v, xs in zip(extension, d))
                              for b, d in tests[i]]
                assert any(membership) and not all(membership)


def reopened(root, pairs, rebuild, ship):
    info = read(root/'activation/E20-h1874'/f'{pairs}-1-{rebuild}-plain')
    queue = {p: (bound, lists) for p, bound, lists in records(Path(info['checkpoint']))}
    assert info['frontier_height'] == 1899 and len(queue) == info['frontier_count']
    assert ship[:1899] in queue
    return queue


def differences(root, family, cut, ship):
    if family == 'E20':
        queues = [reopened(root, pairs, rebuild, ship) for pairs in ('auto', 'scaled', 'selective')
                  for rebuild in ('off', 'intersect')]
    else:
        source = root/'active' if (root/'active').is_dir() else root/f'active-{family.lower()}'
        stage = 'first' if cut == 1922 else 'follow'
        queues = [collect(family, cut, read(source/f'{family}-1-{m}'/stage), ship) for m in modes]
    for suffix in sorted(set.union(*(set(q) for q in queues))):
        states = list(dict.fromkeys(q.get(suffix) for q in queues))
        if len(states) == 1:
            yield 'identical', suffix, None
        elif None in states:
            # Drop even the restrictions of the policies that kept the
            # path. Refute every extension from the bare physical window.
            yield 'absent', suffix, []
        else:
            bounds, lists = zip(*states)
            kind = 'lists' if len(set(bounds)) == 1 else 'bound' if len(set(lists)) == 1 else 'both'
            yield kind, suffix, states


def main(root, dest, activation):
    dest.mkdir(parents=True, exist_ok=False)
    ship = tuple(trajectory(here.parent/'ships/b36s245-3c8-w20even-span2120.rle')[-1])
    groups = {}
    hashes = defaultdict(hashlib.sha256)
    jobs = []
    with tempfile.TemporaryDirectory() as tmp, tempfile.TemporaryFile() as stream:
        exe = Path(tmp)/'extend'
        subprocess.run(['c++', '-std=c++20', '-O3', here/'extend.cpp', '-o', exe], check=True)
        controls(exe, ship)
        for cut in ([1899] if activation else [1922, 1923]):
            goal = 1956 if activation else 1980
            for family in (['E20'] if activation else seeds):
                for kind, suffix, states in differences(root, family, cut, ship):
                    key = family, cut, kind
                    row = groups.setdefault(key, dict(family=family, cut=cut, kind=kind, paths=0,
                                                      visits=0, largest=0, to=goal))
                    row['paths'] += 1
                    hashes[key].update(str(suffix).encode('ascii'))
                    if states is not None:
                        data = question(goal-cut, suffix[-16:], states)
                        hashes[key].update(data)
                        stream.write(data)
                        jobs.append((key, suffix))
                print('Read', family, cut, flush=True)
        stream.seek(0)
        result = subprocess.run([exe, '--compare'], stdin=stream, stdout=subprocess.PIPE, check=True)
        for (key, suffix), line in zip(jobs, result.stdout.splitlines(), strict=True):
            visits, found, *extension = map(int, line.split())
            assert visits > 0 and not found and not extension, (key, suffix, extension)
            row = groups[key]
            row['visits'] += visits
            row['largest'] = max(row['largest'], visits)
    for key, row in groups.items():
        row['sha256'] = hashes[key].hexdigest()
    write(dest/('reopened.csv' if activation else 'ranges.csv'), [groups[k] for k in sorted(groups)])
    print(f'{len(jobs)} differences checked, no distinguishing extension')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path, help='raw active runs')
    parser.add_argument('out', type=Path)
    parser.add_argument('--activation', action='store_true', help='compare E20 reactivation outputs instead')
    args = parser.parse_args()
    main(args.root, args.out, args.activation)
