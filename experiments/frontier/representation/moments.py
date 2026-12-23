"""Propagate independent shifts per job, with a common shift among siblings.

Only sums and intervals enter the calculation. Independent job shifts
let all the extrema in different child subtrees be attained together.
"""
from math import expm1, fsum, log1p
from typing import NamedTuple


class Outcome(NamedTuple):
    certain: int
    low: int
    high: int
    fixed: int
    mean: float
    variance: float
    chance: float


def leaf(n):
    return Outcome(n,n,n,n,float(n),0.,1.)


def independent(parts):
    """Total of independent jobs, selected together."""
    return Outcome(*(sum(r[j] for r in parts) for j in range(4)),
                   fsum(x.mean for x in parts),fsum(x.variance for x in parts),
                   1. if any(x.chance==1 for x in parts) else -expm1(fsum(log1p(-x.chance) for x in parts)))


def combine(edges, step, phase):
    """Average over the common shift. Each edge is (lo, length, outcome)."""
    certain = fixed = 0
    ex, within, events = [],[],[]
    for lo,m,r in edges:
        if not m or not r.high:
            continue
        if (phase-lo)%step<m:
            fixed += r.fixed
        length=min(m,step)
        p=length/step
        ex.append(r.mean*p)
        within.append(r.variance*p)
        if m>=step:
            certain+=r.certain
            start=0
        else:
            start=lo%step
        stop=start+length
        # Add and remove conditional means and extrema at interval
        # endpoints. Products of failure probabilities use log space,
        # with a separate count for zero factors.
        sure=int(r.chance==1)
        q=0. if sure else log1p(-r.chance)
        def span(a,b):
            events.append((a,r.low,r.high,r.mean,sure,q))
            events.append((b,-r.low,-r.high,-r.mean,-sure,-q))
        if stop<=step:
            span(start,stop)
        else:
            span(start,step)
            span(0,stop-step)
    if not events:
        return Outcome(0,0,0,0,0.,0.,0.)
    mean=fsum(ex)
    minimum=1<<60
    maximum=0
    prev=lo=hi=ones=0
    amount=logzero=0.
    between,hit=[],[]
    events.append((step,0,0,0.,0,0.))
    for start,l,h,a,o,q in sorted(events):
        if prev<start:
            fraction=(start-prev)/step
            minimum=min(minimum,lo)
            maximum=max(maximum,hi)
            between.append(fraction*(amount-mean)**2)
            if hi:
                hit.append(fraction*(1. if ones else -expm1(min(0.,logzero))))
        prev=start
        lo+=l
        hi+=h
        amount+=a
        ones+=o
        logzero+=q
    assert not lo and not hi and not ones
    assert certain<=minimum<=fixed<=maximum
    assert minimum-1e-6<=mean<=maximum+1e-6
    variance=0. if minimum==maximum else fsum(within)+fsum(between)
    chance=1. if minimum else min(1.,fsum(hit))
    return Outcome(certain,minimum,maximum,fixed,mean,variance,chance)
