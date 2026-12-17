"""Plot the exact binary data, with no interpolation or geometric warping."""
from PIL import Image, ImageDraw, ImageFont
from pathlib import Path
import json
from unroll import names, phases, project, occurrences, patch

navy = '#112f42'
teal = '#006c68'
orange = '#c23a16'
cream = '#ffe2c8'
grey = '#526972'
paper = '#f4f6f5'
line = '#d8e1e0'
white = '#ffffff'
fontdir = Path('/usr/share/fonts/truetype/lato')
def text(x,y,s,size,color=navy,weight='Regular',anchor='lt'):
    font = ImageFont.truetype(str(fontdir/('Lato-'+weight+'.ttf')),size)
    d.text((x,y),s,fill=color,font=font,anchor=anchor)

def render(s,u,v,w,h,x0,y0,scale,sites,gap):
    d.rectangle((x0,y0,x0+w*scale-1,y0+h*scale-1),fill=line if gap else white)
    for j in range(h):
        for i in range(w):
            b=(i+u,j+v) in s
            focus=any(0<=i+u-x<9 and 0<=j+v-y<5 for x,y in sites)
            color=(orange if b else cream) if focus else (navy if b else white)
            x=x0+i*scale
            y=y0+j*scale
            d.rectangle((x,y,x+scale-1-gap,y+scale-1-gap),fill=color)
    for x,y in sites:
        x=x0+(x-u)*scale
        y=y0+(y-v)*scale
        d.rectangle((x-2,y-2,x+9*scale+1,y+5*scale+1),outline=orange,width=2)

ships=[project(phases(name)) for name in names]
motif=patch(ships[0],3,8,9,5)
locations=[occurrences(s,motif) for s in ships]
counts=[r for r in json.loads(Path('extensions.json').read_text()) if r['h']==18]
im=Image.new('RGB',(1640,1040),paper)
d=ImageDraw.Draw(im)
text(54,45,'KNIGHTSHIPS     /     B3/S23      +      PERIOD 6',22,teal,'Heavy')
text(54,100,'One front, four appearances',60,navy,'Heavy')
text(55,188,'Each orange box is the same 9 × 5 lattice patch. Dark cells show how the surroundings vary.',30,grey)
for i,((x,y),r) in enumerate(zip(locations[0]+locations[1],counts)):
    px=55+i*390
    assert (x,y)==(r['u'],r['v'])
    text(px,276,['Sir Robin','Sprayer A','Sprayer B','Sprayer C'][i],34,navy,'Bold')
    text(px,327,f'u = {x}     v = {y}',24,grey)
    render(ships[int(i>0)],x-5,y-3,19,17,px,380,19,[(x,y)],1)
    a=r['counts']['9']
    m=a['/'.join(motif)]
    assert m==max(a.values())
    text(px,745,f'{len(a)} possible '+('patch' if len(a)==1 else 'patches'),25,grey)
    text(px,790,f'{m:,} / {sum(a.values()):,}',37,orange,'Heavy')
    text(px,845,'distinct 9 × 9 extensions',24,grey)
d.line((55,908,1585,908),fill=line,width=3)
text(55,940,'Counts use a 32 × 26 local box with open edges. Each fraction gives the extensions that start with the shared patch.',24,navy)
text(55,982,'The coordinates mark its upper left corner. Each small square represents one space-time equivalence class.',23,grey)
im.save('motif.png')

im=Image.new('RGB',(1240,2740),paper)
d=ImageDraw.Draw(im)
text(50,40,'UNROLLED LIFE     /     ONE SQUARE PER LATTICE SITE',21,teal,'Heavy')
text(50,95,'Sir Robin',44,navy,'Heavy')
text(625,95,'Sprayer',44,navy,'Heavy')
text(50,158,'54 × 204    /    1,767 live sites',23,grey)
text(625,158,'97 × 488    /    3,780 live sites',23,grey)
for i,(s,loc,x0) in enumerate(zip(ships,locations,[113,625])):
    u,v=min(x for x,y in s), min(y for x,y in s)
    w,h=max(x for x,y in s)-u+1,max(y for x,y in s)-v+1
    render(s,u,v,w,h,x0,215,5,loc,0)
    for j,(x,y) in enumerate(loc):
        i0=x0+(x-u+9)*5
        j0=215+(y-v)*5+12
        d.line((i0+3,j0,x0+w*5+12,j0),fill=orange,width=2)
        text(x0+w*5+20,j0,('ABC'[j] if i else 'R'),26,orange,'Heavy','lm')
text(50,1310,'A shared leading edge',34,navy,'Bold')
render(ships[0],3,8,9,5,52,1385,47,locations[0],2)
text(50,1665,'27 live and 18 dead sites match.',27,orange,'Bold')
text(50,1750,'Origin of each match',28,navy,'Bold')
for j,(x,y) in enumerate(locations[0]+locations[1]):
    text(50,1810+j*55,'RABC'[j],26,orange,'Heavy')
    text(105,1810+j*55,f'({x}, {y})',26,navy)
text(50,2085,'Lattice coordinates',28,navy,'Bold')
for j,txt in enumerate(['u = 2x − y','v = 2(x + y) + t','Columns increase to the right.','Rows increase downwards.','Each ship is cropped separately.']):
    text(50,2145+53*j,txt,25,grey)
text(50,2679,'Six physical generations per ship. Both grids use the same scale.',23,grey)
im.save('lattice.png')
