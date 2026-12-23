# What survives seven rounds of selection?

Whole families occasionally protect a real path that looks unpromising
on its own. The same family size can be a very poor choice at another
budget. The data give a reason to **defer** low-ranked siblings together
and a strong reason to preserve access to them.

## Count actual lines of descent

Build the [union of saved prefix trees](../fragments/README.md#inputs)
for each configuration. Mark each distinct full literal tip once using
the first available payload, as in the [single-depth test](APPROX.md).
A band contains the indicated range of **flattened** depths in one
checkpoint or batch of checkpoints. Follow a tip's exact chain of
parents in the tree to the previous band. Merely having an equal
rolling window would be insufficient here. A final tip can be reached
if there is a chain of selected ancestors, one per preceding band.

In E20 and O21 every band is an antichain and every later tip has
exactly one predecessor in the preceding band. At full budget this
accounts for every final tip. The E20 [counts](../search-results/representation/concentration.csv)
show how much a successful-looking experiment can be driven by a few
early paths. Let mᵢ count the final tips under prefix i and M be their
total. The effective count M²/Σmᵢ² is the reciprocal probability that
two uniform final tips drawn with replacement share their ancestor.

| E20 band | Distinct tips | With a final descendant | Largest contribution | Under ship prefix | Effective count |
|---|---:|---:|---:|---:|---:|
| 266 | 307,518 | 3 | 1,983,792 | 1,983,792 | 1.001 |
| 506–530 | 136,953 | 3 | 1,983,792 | 1,983,792 | 1.001 |
| 826–842 | 171,646 | 3 | 1,983,792 | 1,983,792 | 1.001 |
| 1,106–1,130 | 100,440 | 4 | 1,981,616 | 1,981,616 | 1.003 |
| 1,370–1,394 | 1,192,378 | 84 | 1,129,483 | 1,129,483 | 2.33 |
| 1,514–1,538 | 2,265,999 | 528 | 310,231 | 310,231 | 11.89 |
| 1,682–1,706 | 2,447,982 | 4,726 | 142,923 | 14,406 | 45.86 |
| 1,874–1,898 | 1,984,517 | Final roster | | | |

The ship is the supplied B36/S245 3c/8 even-20 example. The last
roster includes its exact prefix. A later saved tip provides positive
evidence. No inference about failure follows from absence. There is
only one reference path through this data.

O21 has a single decision between depths 218–234 and 330–346.
O25 has four between 28–42, 46–60, 64–78, 82–100 and 442–460.
There are duplicate and nested tips in this latter union. A selected
shorter prefix can cover a descendant of a skipped longer prefix.
Allow **any** selected ancestor in the preceding band. 21,469 of
683,716 distinct second-band tips lack an ancestor in the first.
At full budget all 35,073 final tips are reachable, and one nearest
parent in the preceding band accounts for 33,517 of them. See
[rosters](../search-results/representation/lineage.csv). In these
overlapping bands `final_links` can count the same tip more than once.

## Two repeated decisions

Give each band except the last a quota of floor(f × band size).
The unit of cost is one selected record. Compute scores on the
original roster at each depth. This uses no later labels. It can use
siblings that would no longer exist after a previous selection.
The experiment measures exposure to a **frozen** ranking. It cannot
recreate the costs or the changed roster in a live run.

* **Product** ranks by the product of the five current list lengths.
* **Path** ranks by mean log₂ physical inverse count over up to 24
  disclosed steps, with product rank for fewer than eight. Both
  use midranks normalized within the same depth. **Blend** averages
  the ranks. See [the score definition](APPROX.md).
* **Max**, **mean** and **large** group siblings at a common depth
  by their ancestor 4, 8, 16 or 24 rows back. Rank the whole group
  by maximum path score, mean path score or number of siblings.
  Stop before splitting a group. The 16 and 24 row tests are omitted
  for O25, where the initial layer has only one such family.
* **Spread** sorts by path score within each family, then takes all
  first members in score order, followed by seconds and so on.
  The sibling ranks stay fixed. Ties and the random control use a
  reproducible PCG64 stream seeded by 20261222 plus the band start.

With **fixed** cutoffs only a tip in the first quota of the full
ranking can be selected. A missing ancestor leaves its slot unused.
Let c(v) be the rank at the end of v's whole group divided by the
band size. The least common fraction needed to select v is

~~~text
r(v) = max(c(v), min r(u) over eligible preceding ancestors u).
~~~

Use 0 for the first band, infinity for a missing link, and no charge
for a final tip. Thus [one pass](lineage.py) gives the
[thresholds](../search-results/representation/priority.csv) for all
fixed budgets. In E20 the ship's path score would require a top
fraction of 5.82%, 0.63%, 0.52%, 0.81%, 18.36%, **43.74%**, 0.03%
at the successive decisions. The largest hurdle is at height 1,514.
Ranking its whole family 24 rows back by maximum lowers this
particular hurdle to 6.69% and raises the worst of the others to
18.05%. Product alone requires 90.16%.

With **refill**, skip unavailable members first, then apply the same
quota down the list. The ordering still uses the original scores.
At each band all fixed survivors remain available under refill by
induction. More early survivors can displace others in a later
refill as f increases, so no monotone threshold is assumed for refill.

## How much survives

E20 with refill at 20% per band. There are 6,622,916 chargeable
records. The parents column counts distinct tips in the penultimate
band with a final descendant, out of 4,726. The ship column means
that the exact ship prefix remains accessible through every decision.

| Order | Selected | Final tips accessible | Parents | Ship |
|---|---:|---:|---:|---|
| Product | 1,324,580 | 860,818 | 1,385–1,386 | No |
| Path | 1,324,580 | 1,391,807 | 2,774 | No |
| Blend | 1,324,580 | 1,328,784 | 2,347 | No |
| Max 4 | 1,324,576 | 1,404,630 | 2,689 | No |
| Max 16 | 1,324,432 | 1,442,377 | 2,322 | Yes |
| Max 24 | 1,322,752 | 1,272,749 | 2,047 | Yes |
| Spread 16 | 93,837 | 0 | 0 | No |
| Spread 24 | 290,996 | 11 | | No |

The parent count for product is bounded over all tie orders. Its
final count could rise by one. The path, blend and max results in
this table are unchanged by any tie order. With a fixed cutoff and
no refill the same 20% loses the ship for max 16 and retains it for
max 24. With 10% and refill **both** reach just 714 final tips,
against 648,689 for path. At 20% on O21, path reaches 65,425 of
72,666 final tips through 553 parents, max 16 reaches 61,676 through
402 and max 24 reaches 51,791 through 350. The one-percent O25
refill counts of 33,577 for path and 60 for product depend heavily
on a single very large subtree and the overlap of the source files.

The [tie check](ties.py) propagates two sets on the antichains.
Every tested sibling group lies below one preceding parent. All its
members are available together. A certainly available group fits
whenever the total size of **possibly** available groups of at least
its score fits. A possibly available group cannot fit if even its
own size plus all **certainly** available strictly better groups
exceeds the quota. For fixed ranks count the whole roster in both
tests. These inclusions are inductive and can be conservative.
They bound any deterministic tie break at each cut.

[All 1,092 tests](../search-results/representation/cascade.csv) ·
[189 bounds](../search-results/representation/ties.csv)

## Implication for an approximate solver

One useful distinction is between **choosing a family for attention**
and **choosing one member to represent its alternatives**. A good
sibling can protect a weak-looking tip. A strong preference for first
representatives can instead remove that tip from every subsequent
band. The effect depends on how the descendants split.

For a bounded first pass I would retain exact resumable intervals for
the untried siblings. At each cut record work, the number of distinct
contributing parents, and the number of their children. A large child
count is a poor substitute for the second measurement. Restore
deferred work at the same breadth layer before certifying exhaustion.
Permanently dropping any interval makes this
an incomplete search. Neither scheduling policy earns a speed estimate
from this test. The [matched next-step sample](APPROX.md#work-can-follow-the-score)
shows why counting tips alone can be misleading.

The [joint test](VOLUME.md#applying-both-decisions) follows each
required route inside the selected job as well. The
[interval analysis](GRID.md#repeating-the-restriction-after-each-saved-cut)
allows a randomized choice within each job and computes the effect
of shared ancestors on the variability of the final count.
