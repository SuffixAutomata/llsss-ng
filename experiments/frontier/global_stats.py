"""Measure sharing across workers and snapshots of an open projected search."""
import csv
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
import sqlite3
import tempfile


def observations(files, p, bits, rate):
    """Yield group, exact key, depth and exact word for a disk-backed sort."""
    num = 2*p
    stride = sum(1 << (j*bits) for j in range(num))
    size = (num*bits+7)//8
    def encode(x):
        return x.to_bytes(size,'big')

    def pack(rows):
        if len(rows)!=num or min(rows)<0 or max(rows) >= 1<<bits:
            raise ValueError('invalid sampled rectangle')
        return sum(v << (i*bits) for i,v in enumerate(rows))

    def record(word,depth,x):
        if x == 0:
            key = word >> (p*bits)
        else:
            if not 1 <= x < bits-2:
                raise ValueError('invalid pair index')
            key = (word>>x) & (3*stride)
        return x,encode(key),depth,encode(word)

    for path in files:
        with path.open() as f:
            marked = False
            for line in f:
                if line.startswith('G1 '):
                    if int(line.split()[1])!=rate:
                        raise ValueError(f'Mismatched interval in {path}')
                    marked = True
                elif line.startswith('X '):
                    raise ValueError(f'{path} exceeded the sample buffer. Groups would be incomplete.')
                elif rate and line.startswith('G '):
                    d,x,*values = map(int,line[2:].split())
                    yield record(pack(values[:num]),d,x)
                elif not rate and line.startswith('S '):
                    values = list(map(int,line[2:].split()))
                    i = 0
                    while i < len(values):
                        d = sum(values[i+j] << (16*j) for j in range(4))
                        i += 4
                        word = pack(values[i:i+num])
                        i += num
                        for _ in range(p):
                            i += 1+values[i]
                        for x in [0,*range(1,bits-2)]:
                            yield record(word,d,x)
                    if i != len(values):
                        raise ValueError(f'Truncated sample in {path}')
            if rate and not marked:
                raise ValueError(f'Missing global observations in {path}. Rebuild the valley binary.')


def factor(words,left,right):
    by_left = defaultdict(set)
    rights = set()
    for w in words:
        by_left[w&left].add(w&right)
        rights.add(w&right)
    classes = Counter(frozenset(v) for v in by_left.values())
    cost = sum(min(m*len(r),m+len(r)) for r,m in classes.items())
    return len(by_left),len(rights),len(classes),cost


def summarize(records,bits,p):
    # Input ordered by x, key, depth. A repeated B block can have several
    # histories A, and a repeated AB can occur at several depths.
    levels = defaultdict(Counter)
    pairs = defaultdict(Counter)
    totals = Counter()
    stride = sum(1 << (j*bits) for j in range(2*p))
    for (x,key),group in groupby(records,key=lambda r:r[:2]):
        seen = set()
        for d,bucket in groupby(group,key=lambda r:r[2]):
            entries = Counter(w for _,_,_,w in bucket)
            visits = sum(entries.values())
            n = len(entries)
            if x == 0:
                a = levels[d]
                a.update(visits=visits,words=n,blocks=1,multi=n>1,
                         same=visits-n,earlier=sum(w in seen for w in entries))
                seen.update(entries)
                continue
            left = stride*((1<<x)-1)
            right = stride*((1<<bits)-(1<<(x+2)))
            # Contrast pooling all windows with processing them separately
            # whenever their older p rows differ. Keep the same separator.
            by_history = defaultdict(list)
            for word in entries:
                w = int.from_bytes(word,'big')
                by_history[w & ((1<<(p*bits))-1)].append(w)
            l,r,classes,cost = factor((w for vs in by_history.values() for w in vs),left,right)
            separate = cost if len(by_history)==1 else sum(
                len(vs) if len(vs)<=4 else factor(vs,left,right)[3] for vs in by_history.values())
            product = l*r
            a = pairs[d,x]
            a.update(groups=1,visits=visits,words=n,left=l,right=r,cross=len(by_history)>1,
                     classes=classes,extra=product-n,nontrivial=min(l,r)>1,
                     closed=product==n and min(l,r)>1,cost=cost,separate=separate)
            a['largest'] = max(a['largest'], n)
        if not x:
            totals.update(blocks=1,words=len(seen),multi=len(seen)>1)
    return levels,pairs,totals


def write_table(out,name,header,rows):
    tmp = out/(name+'.tmp')
    with tmp.open('w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
    tmp.replace(out/name)


def analyze_global(root,cfg,files):
    p,bits,rate = cfg['p'],cfg['bits'],cfg.get('global_every',0)
    print('Whole-key sample' if rate else 'Independent sample only. Sparse groups can hide most sharing.',flush=True)
    out = root/'global'
    out.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        db = sqlite3.connect(Path(tmp)/'keys.db')
        try:
            db.execute('PRAGMA journal_mode=OFF')
            db.execute('PRAGMA cache_size=-65536')
            db.execute('CREATE TABLE events(x INTEGER, key BLOB, depth INTEGER, word BLOB)')
            db.executemany('INSERT INTO events VALUES(?,?,?,?)',observations(files,p,bits,rate))
            rows = db.execute('SELECT * FROM events ORDER BY x,key,depth')
            levels,pairs,totals = summarize(rows,bits,p)
        finally:
            db.close()
    fields = 'visits words blocks multi same earlier'
    def vals(c):
        return [c[k] for k in fields.split()]
    write_table(out,'depth.csv','depth '+fields,([d,*vals(a)] for d,a in sorted(levels.items())))
    combined = Counter()
    for a in levels.values():
        combined.update(a)
    print(f"{combined['visits']:,} block observations, {totals['words']:,} distinct full windows, "
          f"{combined['same']:,} repeats within depth, {combined['earlier']:,} additional depth occurrences")
    print(f"{totals['blocks']:,} distinct newest blocks, {totals['multi']:,} with multiple older blocks")
    write_table(out,'blocks.csv','rate visits words blocks multi same earlier',
                [[rate,combined['visits'],totals['words'],totals['blocks'],totals['multi'],
                  combined['same'],combined['earlier']]])
    fields = 'groups nontrivial closed visits words left right classes extra cost largest cross separate'
    write_table(out,'pairs.csv','depth x '+fields,([d,x,*vals(a)] for (d,x),a in sorted(pairs.items())))
    pooled = defaultdict(Counter)
    for (d,x),a in pairs.items():
        peak = max(pooled[x]['largest'],a['largest'])
        pooled[x].update(a)
        pooled[x]['largest'] = peak
    write_table(out,'positions.csv','x '+fields,([x,*vals(a)] for x,a in sorted(pooled.items())))
    for x,a in sorted(pooled.items()):
        print(f"Pair {x}: {a['groups']:,} groups, {a['words']:,} windows, "
              f"{a['extra']:,} extra combinations, {1-a['cost']/a['words']:.2%} entry savings, "
              f"pooling delta {(a['separate']-a['cost'])/a['words']:+.2%}, largest group {a['largest']:,}")
    print(out)
