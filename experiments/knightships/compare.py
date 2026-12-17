"""Find exact translated matches. Requires a C++17 compiler."""
import subprocess
import tempfile
from pathlib import Path
from unroll import names, phases, bounds, grid, project, patch

a,b = [project(phases(n)) for n in names]
data = ''
for s in (a,b):
    x,y,X,Y = bounds(s)
    data += f'{x} {y} {X-x+1} {Y-y+1}\n{grid(s)}\n'
with tempfile.TemporaryDirectory() as d:
    exe = Path(d)/'scan'
    subprocess.run(['g++','-std=c++17','-O3','scan.cpp','-o',exe],check=True)
    result = subprocess.check_output([exe],input=data,text=True)
rows = sorted([list(map(int,s.split())) for s in result.splitlines()], reverse=True)
with open('rectangles.csv','w') as out:
    print('live,u,v,width,height,du,dv',file=out)
    for n,x,y,w,h,i,j in rows:
        first = patch(a,x,y,w,h)
        assert first == patch(b,x+i,y+j,w,h)
        assert sum(row.count('*') for row in first) == n
        print(n,x,y,w,h,i,j,sep=',',file=out)
print('Highest three scores',rows[:3])
