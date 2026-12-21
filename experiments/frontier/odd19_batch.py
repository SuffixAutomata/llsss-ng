"""Repeated time-to-first-ship trials, serialized to avoid CPU contention."""
import csv
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

from ships import read, step, verify

ROOT = Path(__file__).resolve().parents[2]
FRONT = Path(__file__).resolve().parent


def validate(directory):
    file = directory/'ship.rle'
    rule, cells = read(file)
    if rule != 'B36/S245' or 'phases 0..4 left-to-right; gap=16' not in file.read_text():
        raise ValueError('Unexpected phase layout')
    # Each of the five tiles includes two columns of padding on each side.
    phases = [{(x-i*39,y) for x,y in cells if 0 <= x-i*39 < 23} for i in range(5)]
    if sum(map(len,phases)) != len(cells):
        raise ValueError('Live cells in inter-phase gaps')
    # Tiles are displayed in a moving coordinate system.
    def aligned(phase):
        top = min(y for _,y in phase)
        return {(x,y-top) for x,y in phase}
    for before,after in zip(phases,phases[1:]+phases[:1]):
        if aligned(step(rule,before)) != aligned(after):
            raise ValueError('Phase mismatch')
    width,edge,dy,rows = verify(rule,phases[0],2,5)
    if (width,edge,dy) != (19,'odd',-2):
        raise ValueError('Unexpected dimensions')
    # Translating in y or advancing a phase adds a constant to 5*y+2*t.
    # The trimmed row sequence therefore gives an exact canonical key.
    return tuple(rows)


def run(out, rounds, local, group):
    out.mkdir(parents=True,exist_ok=False)
    # Alternate the position of an ordinary control within each block.
    with (out/'times.csv').open('w') as stream:
        table = csv.writer(stream,lineterminator='\n')
        table.writerow('run every global_every seed seconds choices kept m_choices_s deepest span rss_mib data_mib overflow'.split())
        for block in range(rounds):
            for j in range(3):
                i = block*3+j+1
                dense = j != block%3
                seed = 290000+i
                path = out/f'run{i:02}'
                if dense:
                    command = [sys.executable,'-B',FRONT/'valley.py','start',path,'2c5-w19',
                               '--rule','B36/S245','--symmetry','odd','--threads','16',
                               '--every',str(local),'--global-every',str(group),'--sample-seed',str(seed)]
                else:
                    path.mkdir()
                    command = [ROOT/'rlife','llsss','--adaptive-returns=rows','--rule','B36/S245',
                               '--threads','16','--symmetry','odd','2c5-w19','--phase-progress',
                               '--phase-timings','--partials','none','--partial-output',path/'ship.rle',
                               '--status-output',path/'status.json','--checkpoint-seconds','180',
                               '--savedir',path,'--save','pause']
                with (out/(path.name+'.log')).open('w') as log:
                    start = perf_counter()
                    subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
                    seconds = perf_counter()-start
                status = json.loads((path/'status.json').read_text())
                rows = validate(path)
                if status['reason'] != 'completion' or status['height'] != len(rows)+20:
                    raise ValueError('Bad completion')
                epochs = list(path.glob('epoch-*.dat'))
                size = sum(f.stat().st_size for f in epochs)
                overflow = 0
                for file in epochs:
                    with file.open('rb') as f:
                        overflow += sum(line.startswith(b'X ') for line in f)
                trial = [path.name,local if dense else 0,group if dense else 0,seed if dense else 0,
                         round(seconds,6),status['choices'],status['kept'],round(status['choices']/seconds/1e6,3),
                         status['deepest_prefix'],len(rows),round(status['max_rss_bytes']/2**20,2),round(size/2**20,2),overflow]
                table.writerow(trial)
                stream.flush()
                print(*trial,flush=True)


if __name__ == '__main__':
    run(Path(sys.argv[1]).resolve(), *map(int,sys.argv[2:]))
