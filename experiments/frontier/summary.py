"""Compare seam policies on the same complete layers. Generate an SVG profile."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median
import sys


def rows(directory, table):
    with (directory/(table+'.csv')).open() as f:
        for item in csv.DictReader(f):
            key = item.pop('case')
            yield key, {k:int(v) for k,v in item.items()}


def chart(out, key, cuts, savings):
    # Horizontal axis is depth, vertical axis is seam origin (axis to edge).
    items = sorted(cuts)
    width = 1100
    dx = 950 / len(items)
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} 425" width="{width}" height="425">',
           '<rect width="100%" height="100%" fill="#f7f9fa"/>',
           '<g font-family="DejaVu Sans,sans-serif" fill="#192d42" font-size="13">']

    def text(x,y,s,size=13):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}">{s}</text>')

    def rect(x,y,w,h,color,title):
        svg.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
                   f'fill="{color}"><title>{title}</title></rect>')

    text(26,32,'B36/S245    3c/8    even width 20',22)
    text(26,58,'Savings in pair entries after 8 rows, by separator position. Each column starts at a different prefix of the ship.')
    text(26,92,'Pair start')
    for i in range(1,8):
        text(54,100+i*29,str(i))
    colors = ['#ecf2f2','#c5e6df','#87cfc4','#389c9c','#176479','#093651']
    missing = '#ccbfb1'
    for j,cut in enumerate(items):
        x = 102+j*dx
        for i in range(1,8):
            value = savings.get((key,cut,8),{}).get(i)
            y = 109+(i-1)*29
            msg = f'Cut {cut}, columns {i} and {i+1} — '
            if value is None:
                rect(x,y,dx+0.04,28,missing,msg+'incomplete layer')
            else:
                rect(x,y,dx+0.04,28,colors[min(5,int(10*value))],msg+f'{value:.1%}')
        if j%20 == 0:
            text(x-3,337,cut)
    text(26,337,'Cut')
    for i,s in enumerate(['0–10%', '10–20%', '20–30%', '30–40%', '40–50%', '50%+', 'over cap']):
        rect(103+128*i,359,22,15,(colors+[missing])[i],s)
        text(132+128*i,372,s)
    text(26,406,'Cut counts unrolled rows after the initial blank window. Pair starts count from 0 at the axis. Hover for individual values.',12)
    svg.append('</g></svg>')
    (out/'even.svg').write_text('\n'.join(svg)+'\n')


def main(out):
    cuts = defaultdict(list)
    savings = defaultdict(dict)
    mass = {}
    for key,r in rows(out,'cuts'):
        cuts[key,r['cut']%11].append(r)
    for key,r in rows(out,'splits'):
        idx = key,r['cut'],r['depth']
        mass[idx] = r['windows']
        savings[idx][r['x']] = 1 - r['cost']/r['windows']
    with (out/'summary.csv').open('w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('case offset cuts median_limit complete32 complete8 windows8 center fixed_x fixed pilot oracle'.split())
        for (key,offset),samples in sorted(cuts.items()):
            ok = [r['cut'] for r in samples if r['limit'] >= 8]
            if not ok:
                continue
            xs = sorted(savings[key,ok[0],8])
            mid = (len(xs)+1)//2
            def best(cut,d):
                return max(xs,key=lambda x:(savings[key,cut,d][x],-abs(x-mid),-x))
            den = sum(mass[key,c,8] for c in ok)
            def score(choose):
                return sum(mass[key,c,8]*savings[key,c,8][choose(c)] for c in ok)/den
            fixed = max(xs,key=lambda x:score(lambda c:x))
            scores = [score(lambda c:x) for x in [mid,fixed]]
            scores.extend(score(lambda c:best(c,d)) for d in (4,8))
            a,b,c,d = [f'{v:.2%}' for v in scores]
            w.writerow([key,offset,len(samples),median(r['limit'] for r in samples),
                        sum(r['limit']==32 for r in samples),len(ok),den,a,fixed,b,c,d])
            if key.startswith('b36s245-3c8-') and offset == 0:
                chart(out,key,[r['cut'] for r in samples],savings)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
