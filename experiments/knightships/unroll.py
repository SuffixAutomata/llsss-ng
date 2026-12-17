from collections import Counter
import re
from pathlib import Path
names=['sir-robin','sprayer']
def read(name):
    body=''.join(s for s in Path(name+'.rle').read_text().splitlines() if s and s[0] not in '#x')
    assert re.fullmatch(r'(\d*[bo$])+!',body)
    x=y=0
    a=set()
    for k,ch in re.findall(r'(\d*)([ob$])',body):
        n=int(k or 1)
        if ch=='$':
            x=0
            y+=n
        else:
            if ch=='o':
                a.update((i,y) for i in range(x,x+n))
            x+=n
    return a
def step(a):
    c=Counter((x+i,y+j) for x,y in a for i in [-1,0,1] for j in [-1,0,1] if i or j)
    return {z for z,v in c.items() if v==3 or v==2 and z in a}
def phases(name):
    a=[read(name)]
    for i in range(6): a.append(step(a[-1]))
    return a
def bounds(a):
    x,y=zip(*a)
    return min(x),min(y),max(x),max(y)
def project(a):
    return {(2*x-y,2*(x+y)+t) for t,plane in enumerate(a[:6]) for x,y in plane}
def grid(a):
    x,y,X,Y=bounds(a)
    return '\n'.join(''.join('*' if (u,v) in a else '.' for u in range(x,X+1)) for v in range(y,Y+1))


def patch(s, u, v, width, height):
    return tuple(''.join('*' if (u+i,v+j) in s else '.' for i in range(width))
                 for j in range(height))


def occurrences(s, pattern):
    # Every placement must align this live cell.
    anchor = pattern[0].index('*')
    return sorted(((x-anchor,y) for x,y in s
                   if patch(s,x-anchor,y,len(pattern[0]),len(pattern)) == pattern),
                  key=lambda z:z[1])


def verify(a, s):
    assert a[6] == {(x-1,y-2) for x,y in a[0]}
    assert all(len(a[0]) != len(p) for p in a[1:6])
    assert len(s) == sum(map(len,a[:6]))
    restored = [set() for _ in range(6)]
    for u,v in s:
        x,t = divmod(v+2*u,6)
        restored[t].add((x,2*x-u))
    assert restored == a[:6]
    # A separate check directly on the quotient, including all possible births.
    offsets = [(-1,-4), (1,-2), (3,0), (-2,-2), (2,2), (-3,0), (-1,2), (1,4)]
    counts = Counter((u+i,v+j) for u,v in s for i,j in offsets)
    produced = {(u,v+1) for (u,v),n in counts.items()
                if n == 3 or (n == 2 and (u,v) in s)}
    assert produced == s


def main():
    import json
    records = {}
    for name in names:
        a = phases(name)
        s = project(a)
        verify(a,s)
        Path(name+'.txt').write_text(grid(s)+'\n')
        if name == 'sir-robin':
            motif = patch(s,3,8,9,5)
            larger = patch(s,4,8,11,8)
        records[name] = dict(bounds=bounds(s), population=list(map(len,a)),
                             unrolled=len(s), shift=[-1,-2],
                             matches=occurrences(s,motif), larger=occurrences(s,larger))
    assert records['sir-robin']['matches'] == [(3,8)]
    assert records['sprayer']['matches'] == [(17,23),(-5,94),(-51,318)]
    assert records['sprayer']['larger'] == [(-4,94)]
    results = json.dumps(dict(ships=records,motif=motif,larger=larger),indent=2)
    Path('checks.json').write_text(results+'\n')
    print(results)


if __name__ == '__main__':
    main()
