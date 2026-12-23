"""An independent-collision estimate for a recurrent positive filter.

Uses only the empirical distribution of failed subtree sizes. Produces
predictions with no fitted parameters.
"""
from pathlib import Path
import csv
import numpy as np
import sys


def solve(hist, n, b, k):
    a = np.atleast_1d(hist)
    seed = 1-a["dead"].sum()/n
    x = seed
    size = a["size"].astype(float)
    for step in range(10000):
        prob = (-np.expm1(-k*x/b))**k
        strict = (1-prob)**(size-1)
        add = (a["dead"]*(1-strict)).sum()
        nxt = seed+add/n
        if abs(x-nxt)<1e-11:
            break
        x = nxt
    else:
        raise ArithmeticError("failed to converge")
    lost = 1-strict*(1-prob)
    return [step+1,seed,x,prob,*(np.dot(a[col],lost) for col in ("dead","roots","root_work"))]


def main(out):
    with (out/"estimate.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("family bits_per_frame lanes iterations seed_fraction inserted_fraction query_error "
                        "extra extra_roots extra_work".split())
        for f in ("A","B"):
            hist = np.genfromtxt(out/(f+".descendants.csv"),names=True,delimiter=",",dtype=np.int64)
            with (out/(f+".record.csv")).open() as file:
                n = int(next(csv.DictReader(file))["frames"])
            for b in [.125,.1875,.25,.3125,.375,.5,.75,1.,2.,4.]:
                for k in [1,2,4,6,8]:
                    writer.writerow([f,b,k,*solve(hist,n,b,k)])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
