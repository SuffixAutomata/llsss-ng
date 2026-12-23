"""Cross-check the offset sweep using integer moments and explicit active sets."""
from decimal import Decimal, localcontext
from math import isclose, sqrt


def joint(outcomes):
    # If all means are scaled by D, second moments are scaled by D².
    # Conditional independence lets us add variances in integer units.
    total = spread = 0
    miss = Decimal(1)
    for m,second,q in outcomes:
        total += m
        spread += second - m*m
        miss *= q
    return total,total*total+spread,miss


def integrate(edges,step):
    cuts = {0,step}
    for lo,m,_ in edges:
        if 0<m<step:
            cuts.update((lo%step,(lo+m)%step))
    points = sorted(cuts)
    first = second = 0
    miss = Decimal(0)
    for a,b in zip(points,points[1:]):
        # Deliberately test each interval anew on every piece. The
        # offsets for siblings are shared until the next job starts.
        x,y,q = joint(value for lo,m,value in edges if (a-lo)%step<m)
        first += (b-a)*x
        second += (b-a)*y
        miss += (b-a)*q
    # The new common denominator is D times step.
    return first,second*step,miss/step


def check(layers,intervals,step,result):
    with localcontext() as context:
        context.prec = 96
        previous = {}
        denominator = 1
        for layer in layers:
            current = {}
            for key,children in layer.items():
                edges = []
                for i,j,n in children:
                    child = (n,n*n,Decimal(0)) if n else previous[j]
                    if child[0] and intervals[i][1]:
                        edges.append((*intervals[i],child))
                current[key] = integrate(edges,step)
            denominator *= step
            previous = current
        a,b,miss = joint(previous.values())
        assert isclose(result.mean,a/denominator,rel_tol=1e-11)
        assert isclose(sqrt(result.variance),sqrt((b-a*a)/denominator**2),rel_tol=1e-11)
        assert isclose(result.chance,float(1-miss),rel_tol=1e-11)
