"""Independent scalar checks on saved layer samples and separator accounting."""
from pathlib import Path
import csv
import sys
from report import layers, split


def evolve(rows, edge, bits, birth, survival):
    def cell(row, x):
        if x < 0:
            if edge == 'bg':
                return 0
            x = -x if edge == 'odd' else -1-x
        return (row >> x) & 1

    out = 0
    for x in range(-1 if edge == 'bg' else 0, bits+1):
        alive = cell(rows[1], x)
        count = sum(cell(v, x+j) for v in rows for j in (-1,0,1)) - alive
        if count in (survival if alive else birth):
            if x < 0 or x == bits:
                raise ValueError('exterior birth')
            out |= 1 << x
    return out


def check(root):
    # Pair 1,2 is fixed. A full product on the outer bits and its
    # diagonal require one and two context classes, respectively.
    assert list(split([[0],[1],[8],[9]],4,2,1)) == [(1,1,0,1,0,1,4)]
    assert list(split([[0],[9]],4,2,1)) == [(1,1,0,0,2,2,2)]
    total = 0
    with (root/'cases.csv').open() as file:
        for case in csv.DictReader(file):
            key = case['case']
            k,p,bits = [int(case[x]) for x in ('k','p','bits')]
            birth,survival = [set(map(int,s[1:])) for s in case['rule'].split('/')]
            seq = [0]*(2*p)+list(map(int,(root/(key+'.rows')).read_text().splitlines()[1].split()))+[0]*(2*p)

            def verify(path, start):
                for h in range(start, len(path)):
                    v = evolve((path[h-2*p],path[h-p],path[h]),case['edge'],bits,birth,survival)
                    if v != path[h-p+k]:
                        raise ValueError((key,h,v,path[h-p+k]))

            verify(seq,2*p)
            for (cut,*_), data in layers(root/(key+'.raw')):
                for (depth,*_), words in data:
                    if not words:
                        continue
                    for i in {0, len(words)//2, len(words)-1}:
                        word = words[i]
                        path = seq[cut:cut+2*p]+word[-depth:]
                        if path[-2*p:] != word:
                            raise ValueError('wrong overlap')
                        verify(path,2*p)
                        total += 1
    print(f'Checked scalar evolution for every ship and {total} alternative-layer samples.')


if __name__ == '__main__':
    check(Path(sys.argv[1]))
