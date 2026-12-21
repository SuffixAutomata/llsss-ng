"""Small exact fixtures for cross-prefix statistics. No solver run required."""
from pathlib import Path
from tempfile import TemporaryDirectory

from global_stats import observations, summarize
from report import split


def check():
    bits, p = 10, 5
    # One nontrivial Cartesian product at x=4. Older rows determine the
    # left value, newest rows determine the right value.
    words = [[a]+[0]*8+[b] for a in (1,2,3) for b in (64,128,192)]
    visits = [(10,w) for w in words]+[(10,words[0]),(11,words[0])]
    with TemporaryDirectory() as name:
        path = Path(name)/'example'
        path.write_text('S '+' '.join(' '.join(map(str,[d,0,0,0,*w,0,0,0,0,0]))
                                      for d,w in visits)+'\n')
        independent = sorted(observations([path],p,bits,0))
        path.write_text('G1 1\n'+''.join('G '+' '.join(map(str,[d,x,*w]))+'\n'
                                      for d,w in visits for x in range(8)))
        records = sorted(observations([path],p,bits,1))
        assert records == independent
    levels,pairs,totals = summarize(records,bits,p)
    assert totals == dict(words=9,blocks=3,multi=3)
    assert levels[10]['same']==1 and levels[11]['earlier']==1
    assert pairs[10,4]['cost']==6 and pairs[10,4]['separate']==9
    assert pairs[10,4]['closed']==1 and pairs[10,4]['extra']==0
    for x,g,_,_,extra,classes,cost in split(words,bits,2,2*p):
        assert [pairs[10,x][k] for k in ['groups','extra','classes','cost']]==[g,extra,classes,cost]
    print('Global sample checks passed')


if __name__=='__main__':
    check()
