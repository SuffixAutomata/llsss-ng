"""Run an instrumented open row search and analyze committed samples offline."""
import argparse
import csv
import fcntl
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import threading
from collections import Counter, defaultdict

from report import split

BIN = Path(__file__).resolve().parents[2]/'build/valley'


def start_config(args):
    if args.every < 1024:
        print('Dense local sampling can consume substantial memory between snapshots.',flush=True)
    m = re.fullmatch(r'(\d*)c([2-8])-w(\d+)', args.search)
    if not m:
        raise SystemExit('Expected e.g. 3c8-w20')
    k,p,w = int(m[1] or '1'),int(m[2]),int(m[3])
    edge = args.symmetry
    if edge != 'asymmetric' and w%2 != int(edge=='odd'):
        raise SystemExit('Incompatible width and symmetry')
    bits = w if edge == 'asymmetric' else (w+1)//2
    if not (k > 0 and 2*k < p and math.gcd(k,p)==1 and 10 <= bits <= 15) or (
            bits == 10 and k == 1 and p >= 7):
        raise SystemExit('This experiment needs coprime projected rows with 10–15 free bits')
    return dict(search=args.search, rule=args.rule, edge=edge, bits=bits, k=k, p=p,
                interval=args.every, threads=args.threads, seconds=args.seconds,
                global_every=args.global_every, sample_seed=args.sample_seed)


def run(root, cfg, fresh):
    with (root/'search.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit('A search is already running in this directory')
        if not fresh:
            if (root/'status.json').exists():
                old = json.loads((root/'status.json').read_text())
                if old['reason'] in ('completion','exhausted'):
                    raise SystemExit('Already finished')
            if not (root/'save_latest').is_file():
                raise SystemExit('No checkpoint available')
        command = [BIN/'rlife','llsss','--threads',str(cfg['threads']),'--phase-progress',
                   '--phase-timings','--save','pause','--checkpoint-seconds',str(cfg['seconds']),
                   '--savedir','.', '--status-output','status.json','--partials','none',
                   '--partial-output','ship.rle']
        if fresh:
            command += ['--adaptive-returns=rows','--rule',cfg['rule'],'--symmetry',cfg['edge'],cfg['search']]
        else:
            command += ['--load','save_latest']
        # Preserve the lock across exec. Ctrl+C goes straight to the solver.
        os.set_inheritable(lock.fileno(),True)
        os.environ['RLIFE_VALLEY_INTERVAL'] = str(cfg['interval'])
        os.environ['RLIFE_VALLEY_GLOBAL'] = str(cfg.get('global_every',0))
        os.environ['RLIFE_VALLEY_BITS'] = str(cfg['bits'])
        os.environ['RLIFE_VALLEY_SEED'] = str(cfg.get('sample_seed',0))
        os.chdir(root)
        os.execv(command[0],command)


def epochs(root, levels):
    start = 0
    files = []
    while (path := root/f'epoch-{start}.dat').is_file():
        with path.open() as f:
            version, a, b = f.readline().split()
            if version!='V1' or int(a)!=start or int(b)<=start:
                raise ValueError(f'Invalid epoch {path}')
            count = 0
            for line in f:
                if line.startswith(('S ', 'G1 ')):
                    break
                label,d,t,k,g,e = line.split()
                if label != 'D':
                    raise ValueError(path)
                count += int(t)
                levels[int(d)].update(trials=int(t), kept=int(k), gaps=int(g), eligible=int(e))
            if count != int(b)-start:
                raise ValueError(f'Inconsistent totals in {path}')
        files.append(path)
        start = int(b)
    if (root/'status.json').is_file():
        status = json.loads((root/'status.json').read_text())
        if status['choices'] > start or (status['choices'] == start and
              status['kept'] != sum(s['kept'] for s in levels.values())):
            raise ValueError('Epoch totals disagree with solver')
        if status['choices'] == start:
            print('Last solver status:',status['reason'])
    print(f'{len(files):,} snapshots, {start:,} trials, {sum(v["eligible"] for v in levels.values()):,} '
          f'sampleable prefixes, deepest decision {max(levels, default=0):,}',flush=True)
    return files


def emit(out, name, fields, rows):
    tmp = out/(name+'.tmp')
    with tmp.open('w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)
    tmp.replace(out/name)


def analyze(root, cfg, files, levels, cap):
    out = root/f'analysis-{cap}'
    out.mkdir(exist_ok=True)
    bits = cfg['bits']
    n = 2*cfg['p']
    mid = (bits-2)//2
    positions = range(1,bits-2)
    horizons = sorted({1,2,4,8,n,16,32})
    layers = defaultdict(Counter)
    scores = defaultdict(Counter)
    bands = defaultdict(Counter)
    def record(cut,limit,data):
        levels[cut]['samples'] += 1
        pilot = None
        for d in horizons:
            a = layers[cut,d]
            a['samples'] += 1
            if d > limit:
                a['capped'] += 1
                continue
            paths,windows,words = data.get(d,(0,0,[]))
            if not paths:
                a['dead'] += 1
                continue
            a.update(paths=paths, windows=windows, live=1)
            if d not in (4,8,n):
                continue
            if len(words) != windows:
                raise ValueError('Missing alternatives')
            costs = {}
            for x,g,t,e,extra,c,cost in split(words,bits,2,d):
                costs[x] = cost
                scores[cut,d,x].update(groups=g,trivial=t,exact=e,extra=extra,classes=c,cost=cost)
            if d == 4:
                pilot = min(positions,key=lambda x:(costs[x],abs(x-mid),x))
            a.update(pilot=costs[pilot],oracle=min(costs.values()))
            if d == 8:
                future = 'capped' if limit < 32 else 'live' if 32 in data and data[32][0] else 'dead'
                band = 1 << (data[4][1].bit_length()-1)
                bands[band,future].update(samples=1,windows=windows,center=costs[mid],
                                           pilot=costs[pilot],oracle=min(costs.values()))
    # Stream snapshots into one process to build the transfer tables once.
    cmd = [BIN/'replay',cfg['rule'],str(cfg['k']),str(cfg['p']),cfg['edge'],str(bits),str(cap)]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        errors = []
        def feed():
            try:
                with proc.stdin:
                    for path in files:
                        with path.open('rb') as f:
                            shutil.copyfileobj(f,proc.stdin)
            except Exception as exc:
                errors.append(exc)
        worker = threading.Thread(target=feed,daemon=True)
        worker.start()
        cut = None
        try:
            for line in proc.stdout:
                tag,*tokens = line.split()
                if tag==b'C':
                    if cut is not None:
                        record(cut,limit,data)
                    cut,limit = map(int,tokens)
                    data = {}
                elif tag==b'L':
                    d,_,paths,windows = map(int,tokens)
                    data[d] = paths, windows, []
                elif tag==b'W':
                    data[d][2].append(list(map(int,tokens)))
                else:
                    raise ValueError('Invalid replay record')
            if cut is not None:
                record(cut,limit,data)
        except BaseException:
            proc.kill()
            raise
        worker.join()
        if proc.wait() or errors:
            raise RuntimeError(f'Replay failed {errors}')
    def values(a,keys):
        return [a[k] for k in keys.split()]
    fields = 'trials kept gaps eligible samples'
    emit(out,'depth.csv','depth '+fields,([d,*values(a,fields)] for d,a in sorted(levels.items())))
    fields = 'samples capped dead live paths windows'
    emit(out,'layers.csv','depth horizon '+fields,([*k,*values(a,fields)] for k,a in sorted(layers.items())))
    fields = 'groups trivial exact extra classes cost'
    emit(out,'splits.csv','depth horizon pair windows '+fields,
         ([d,h,x,layers[d,h]['windows'],*values(a,fields)] for (d,h,x),a in sorted(scores.items())))
    fields = 'samples windows center pilot oracle'
    emit(out,'families.csv','min4 max4 at32 '+fields,
         ([b,2*b-1,state,*values(a,fields)] for (b,state),a in sorted(bands.items())))
    summary = []
    for h in horizons:
        a = Counter()
        for (depth,d),part in layers.items():
            if d == h:
                a.update(part)
        print(f"+{h:2}: {a['samples']:,} samples, {a['dead']:,} dead, {a['live']:,} live, {a['capped']:,} capped",end='')
        entry = [h,*values(a,'samples dead live capped paths windows')]
        if h in (4,8,n) and a['windows']:
            cost = Counter()
            for (_,d,x),v in scores.items():
                if d==h:
                    cost[x] += v['cost']
            fixed = min(positions,key=cost.get)
            gain = [f"{1-v/a['windows']:.2%}" for v in [cost[mid],cost[fixed],a['pilot'],a['oracle']]]
            print(f"   center {gain[0]}, fixed x={fixed} {gain[1]}, pilot {gain[2]}, oracle {gain[3]}",end='')
            entry.extend([fixed,*gain])
        else:
            entry.extend(['']*5)
        print()
        summary.append(entry)
    emit(out,'summary.csv','horizon samples dead live capped paths windows fixed_x center fixed pilot oracle',summary)
    chart(out,cfg,levels,layers,scores)
    print(out)


def chart(out,cfg,levels,layers,scores):
    """Pool adjacent depths. Display the denominator next to both signals."""
    bits = cfg['bits']
    width = max(1,math.ceil(max(levels,default=0)/128))
    groups = defaultdict(Counter)
    costs = Counter()
    for (d,h),a in layers.items():
        if h == 8:
            groups[(d-1)//width].update(a)
    for (d,h,x),a in scores.items():
        if h == 8:
            costs[(d-1)//width,x] += a['cost']
    n = 1 + max(groups,default=0)
    dx = 930/n
    foot = 210 + (bits-3)*25
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 {foot+95}" width="1100" height="{foot+95}">',
           '<rect width="100%" height="100%" fill="#f8fafb"/>',
           '<g font-family="DejaVu Sans,sans-serif" font-size="13" fill="#163145">']
    def label(x,y,s,size=13):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}">{s}</text>')
    def rect(x,y,w,h,color,tip):
        svg.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
                   f'fill="{color}"><title>{tip}</title></rect>')
    from html import escape
    label(28,33,escape(f"{cfg['rule']}    {cfg['search']}    {cfg['edge']}    ·    eight-row continuations"),22)
    label(28,60,'Top bars show the fraction of complete probes with survivors. Each color shows savings for a two-column separator.')
    label(26,93,'100%')
    label(26,141,'0%')
    label(26,168,'Pair start')
    for x in range(1,bits-2):
        label(54,166+x*25,x)
    palette = ['#e3ecef','#b4dee0','#74c3bb','#2b9693','#136377','#092f49']
    for i in range(n):
        a = groups[i]
        live,done = a['live'],a['live']+a['dead']
        pos = 116+i*dx
        tip = f"Depths {1+i*width}–{(i+1)*width}, {live} of {done} live, {a['capped']} capped"
        rect(pos,87,dx+.04,54,'#e9eef1',tip)
        if done:
            ht = 54*live/done
            rect(pos,141-ht,dx+.04,ht,'#ba692d',tip)
        for x in range(1,bits-2):
            if live:
                v = 1-costs[i,x]/a['windows']
                color = palette[min(5,int(20*v))]
                msg = f"{tip}, {a['windows']} windows, x={x}, {v:.2%} saved"
            else:
                color = '#d5c9ba'
                msg = tip
            rect(pos,174+25*(x-1),dx+.04,24,color,msg)
        if i%math.ceil(n/10)==0:
            label(pos-2,foot-12,1+i*width)
    label(26,foot-12,'Depth')
    for i,name in enumerate(['0–5%', '5–10%', '10–15%', '15–20%', '20–25%', '25%+', 'no live layer']):
        rect(116+i*129,foot+10,19,15,(palette+['#d5c9ba'])[i],name)
        label(140+i*129,foot+23,name)
    label(28,foot+62,f'Each column spans {width} decision depths, excluding the initial blank window. Hover for counts. Sparse bins can be noisy.')
    svg.append('</g></svg>')
    temp = out/'valley.svg.tmp'
    temp.write_text('\n'.join(svg)+'\n')
    temp.replace(out/'valley.svg')


def positive(text):
    n = int(text)
    if not 1 <= n <= 2**31-1:
        raise argparse.ArgumentTypeError('expected a positive 31-bit integer')
    return n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest='action',required=True)
    for name in ['start','resume','status','report','global']:
        cmd = subs.add_parser(name)
        cmd.add_argument('directory',type=Path)
        if name=='start':
            cmd.add_argument('search',nargs='?',default='3c8-w20')
            cmd.add_argument('--rule',default='B36/S245')
            cmd.add_argument('--symmetry',choices=['odd','even','asymmetric'],default='even')
            cmd.add_argument('--every',type=positive,default=1048576)
            cmd.add_argument('--sample-seed',type=positive,default=0,
                             help='change sampling keys across runs without changing search rules')
            cmd.add_argument('--global-every',type=positive,default=0,
                             help='sample whole newest-block and separator groups at this mean interval')
            cmd.add_argument('--threads',type=positive,default=16)
            cmd.add_argument('--seconds',type=positive,default=180)
        if name=='report':
            cmd.add_argument('--cap',type=positive,default=8192)
    args = parser.parse_args()
    root = args.directory.resolve()
    if args.action in ('start','resume') and not (BIN/'rlife').is_file():
        parser.error('Run bash experiments/frontier/build-valley.sh first')
    if args.action=='start':
        cfg = start_config(args)
        root.mkdir(parents=True,exist_ok=False)
        (root/'config.json').write_text(json.dumps(cfg,indent=2)+'\n')
        run(root,cfg,True)
    cfg = json.loads((root/'config.json').read_text())
    if args.action=='resume':
        run(root,cfg,False)
    levels = defaultdict(Counter)
    files = epochs(root,levels)
    if args.action=='report' and files:
        analyze(root,cfg,files,levels,args.cap)
    if args.action=='global' and files:
        from global_stats import analyze_global
        analyze_global(root,cfg,files)


if __name__=='__main__':
    main()
