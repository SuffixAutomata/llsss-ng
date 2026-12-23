# When one false positive keeps a whole subtree alive

Consider an approximate representation used **inside** backward
reachability. A positive means a state may reach the goal, so a
negative can be decisive. Its reliability requires two separate
facts.

* The represented graph includes every relevant transition. Mark
  exits and incomplete states as open unless an exact reason
  discharges the missing alternatives.
* Every reachable state passes the filter. Extra positives can cause
  more work, and can themselves generate further positives.

There is a sharp accuracy threshold in the second condition on the
[late probe trees](PROOFS.md). The threshold depends on the tree,
the direction in which information flows, and how often a false
answer is reused. The first condition remains the expensive one.

## An exact finite test of feedback

Take the forest of probe frames in each late family separately.
A tried row that immediately failed adds no child. Mark a terminal
witness, an unfinished budget exit and a frame with an inherited
lexical bound as open. Mark their ancestors. This supplies the
uncompressed comparison set S. The [implementation](escape.cpp)
checks that this is precisely the complement of the certified
failures. S has 1,216,147 of 79,350,339 frames in A and 603,912 of
51,858,336 in B. At the roots one A frame with a lower bound is
conservatively marked open in addition to the 30,632 retained
records. The failed populations are 2,962,463 and 3,491,144 roots.

Use k independent lanes of a bit table sharing b bits per **visited
frame** in total. A positive sets one location per lane. A query
requires all k locations. A frame has a stable index within the
replay, used for hashing. The experiment needs no assumption about
collision resistance. A collision can only add a possible state.

The [literal census](PROOFS.md) found no equal rolling windows within
either forest. Random mappings of the indexes are a control for
random mappings of these distinct states. Indexing a different graph
would require stable identities there. For comparison, other tests
hash actual lists of rows or pairs of lists. Even exact individual
list identities can alias very different states when recombined.

Write C(X) for all frames testing positive after inserting X and
Pre for the graph's one-edge predecessor operation. The tests differ
in how long a possible state can influence the others.

* **Static** inserts the exact S, then queries all frames with no
  propagation. It requires hindsight.
* **Stream** makes one reverse preorder pass. A known exit or a
  frame with any positive child is inserted. A table hit also marks
  the frame possible and triggers its parent. A later collision
  cannot affect a result already consumed in this pass.
* **Closure** repeats the scan until no new frame tests positive.
  The inserted set is the least fixed point of
  X = exits ∪ Pre(C(X)). The reported possible set is C(X).
  Already positive frames need no further insertion since all their
  locations are set. Each sweep can add bits. No sweep removes any.

Induction from exits proves that every genuine path to an exit
survives. A finite DAG needs only a reverse topological sweep if
results are consumed once in that order. In a cyclic abstraction,
a negative conclusion requires closure or another inductive proof.
An actual ship has a finite path to an accepting blank state. A cycle
that has been proved unable to reach such a state is harmless for
that objective. A cycle reached at a cutoff with unknown exits must
remain open. A finite tape says nothing about transitions at unseen
states. Even a perfectly accurate table on this tape cannot reject
an arbitrary new prefix.

## Measurements

Extra roots with six lanes, seed 23. The budget excludes rostering,
edge storage, traversal flags and the cost of forming keys.

| Bits per frame | Static A | Stream A | Closure A | Static B | Stream B | Closure B |
|---|---:|---:|---:|---:|---:|---:|
| 0.25 | 2,486 | 9,378 | 2,962,463 | 695 | 1,496 | 3,491,144 |
| 0.3125 | 827 | 2,672 | 2,962,460 | 232 | 420 | 3,559 |
| 0.375 | 268 | 958 | 9,423 | 88 | 157 | 1,095 |
| 0.5 | 53 | 172 | 1,348 | 16 | 40 | 213 |
| 1 | 1 | 5 | 28 | 0 | 1 | 5 |

At b = 0.375 those 9,423 extra A roots account for **6,414,462**
original choices, 7.35% of the failed-root work. A costly subtree has
many opportunities for a single error to save its root. At b = 0.5
the analogous fractions are 1.12% and 0.21%. These are old work
weights. They do not measure the cost of a downstream exact fallback.

Dividing the budget among separate depth tables in proportion to
**visits** made the results worse. At 0.5 bits with six lanes the
closed filters admitted 2,961,862 and 3,489,552 extra roots.
Thirty thousand confirmed A witnesses traverse every depth. The
denominator shrinks from 2,993,096 frames at the root to 44,423 at
depth 39. A filter with the same bit allowance per visited frame is
nearly full near depth 39. Equal **total** bits per depth instead
gave 1,583 and 208 extra roots. In a fully layered implementation a
layer could be discarded after its predecessors are processed.
Allocate by the number of inserted positives and their downstream
consequences, which can vary widely across the graph.

Structured tests provide a second warning. With collision-free
individual list IDs, admitting any frame whose five lists have all
been seen in their respective slots gives 1,795,270 and 2,022,980
extra roots at static lookup. Closure gives 2,895,246 and 3,397,827.
Hashing all five **adjacent pairs** cyclically, at 16 bits per frame
total, still gives 2,041,517 and 2,198,290 extra roots after closure.
This last result includes hash collisions as well as loss of context.
Cheap projections with correlated errors can behave very differently
from random keys.

## Predicting the threshold from subtree sizes

Here is an estimate that uses only counts, with no fitted parameters.
Let N be the number of frames, s the exact open fraction, x the
fraction inserted, and m(v) the size of a certified failed subtree
including its root. Imagine the locations of the inserted elements
are independent and uniform. With xN inserts into bN/k locations
the probability that a location is empty is approximately
exp(−kx/b), from the limit of repeated independent misses. The chance
that an unrelated query passes is approximately

~~~text
p(x) = (1 − exp(−kx/b))^k.
~~~

A failed vertex is inserted if any **strict** descendant happens
to pass. The vertex itself need only pass in order to be reported
possible. Treating the accidental hits within a failed subtree as
independent gives the iteration

~~~text
x₀ = s
xᵢ₊₁ = s + Σ_failed v [1 − (1 − p(xᵢ))^(m(v)−1)] / N
P(v reported possible) ≈ 1 − (1 − p(x))^m(v).
~~~

Thus the size distribution determines how much an error is amplified.
Near zero, the first-order factor in the sum is the total number of
strict descendants over all failed subtrees divided by N. A newly
possible leaf can feed a whole chain of inserts. The equations ignore
dependencies from the actual hashed feedback and shared ancestors.
They are a prediction to check, never a pruning rule.

In A, six lanes and b = 0.3125 give a prediction of 2,962,459 extra
roots at closure. At b = 0.375 the prediction is 9,538. The four
actual counts at the latter setting range from 9,380 to 9,795.
The different threshold in B also appears in the prediction. The
[estimator](propagation.py) takes the failed-subtree histograms alone
plus the total number of frames. It should not be extrapolated to
a graph with a different distribution of paths or shared descendants.

## What it would take to use this

A credible application is a reverse pass over an already available
relation, or a positive support index too large to keep exactly while
joining successive layers. Give each layer a clear lifetime. Keep
exact endpoints for reconstruction, and retain the input data needed
to recompute a collision. Measure occupancy and extra work on held-out
blocks. If saturation is near, use a larger table, an exact partition
or no filter. Never insert a failed state into a collision-prone
table and treat a match as proof of failure.

For these particular forests the probe has already established
its answer by the time one can construct this representation. An
exact bitmap of **roots only** would itself cost about 0.038 and
0.068 bits per visited frame if all one wanted were the root labels.
The experiment isolates error amplification. There is no search
speedup here.

[Predictions](../search-results/representation/estimate.csv) ·
[A random](../search-results/representation/A.escape.csv) ·
[B random](../search-results/representation/B.escape.csv) ·
[A repeats](../search-results/representation/A.repeat.csv) ·
[B repeats](../search-results/representation/B.repeat.csv) ·
[A equal](../search-results/representation/A.equal.csv) ·
[B equal](../search-results/representation/B.equal.csv) ·
[A structured](../search-results/representation/A.structured.csv) ·
[B structured](../search-results/representation/B.structured.csv)
