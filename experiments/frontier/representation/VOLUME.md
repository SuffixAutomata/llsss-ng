# Choosing a job and choosing a path inside it

In one large family it helps to prefer the next row with many
ways to fill the hidden rows. To compare whole jobs the denominator
of that score becomes important. A forced choice has probability
one even if the parent has very few continuations.

There are three useful tests here. All use the archived trajectories
of B36/S245 at 3c/8 even 20 (E20), 3c/8 odd 21 (O21) and 4c/9 odd
25 (O25).

* **Which job?** Among E20 jobs with a disclosed 24-row path, the
  highest tenth by average log count of physical extensions captures
  **58.20%** of the jobs with an observed descendant 64 rows deeper.
  The earlier physical inverse score captures 53.55%. The likelihood
  of the particular disclosed path captures **2.44%**.
* **Which paths inside a job?** At a limit of 1,024 choices per
  generation depth, a pass weighted by hidden completions through
  eight rows retains a route to a later observation in **17,079 of
  18,242** E20 jobs with one. Equal shares retain 9,890. Using the
  exact eight rows of the stored hint reaches 6,227.
* **What happens if we repeat it?** Restrict the first eight rows
  at seven successive E20 cuts. This still exposes 1,306,984 of
  1,984,517 final tips, including the ship prefix. Squaring the
  weights at the same limit leaves just 707. Filtering the jobs
  as well can help a particular witness or cut off nearly all
  subsequent work.

[Counts at the row level](WEIGHTS.md) · [Earlier queue policy](LINEAGE.md) ·
[Shifted intervals](GRID.md) · [Interactive comparison](../search-results/representation/explorer.html#archive)

These tests condition on the available records. They do not count
work in a complete search. Each later tip represents a saved prefix
and can still fail. A tip with no observed descendant could be
untried, interrupted, discarded or dead.

## Restoring the absolute count

Use the [same physical convention](WEIGHTS.md#a-local-distribution-with-a-precise-meaning).
There are five current lists D₀,…,D₄ at all three speeds and widths
here. Each listed row satisfies its physical inverse equation. Put
d = p−k = 5 and j = d−k. Write Z(H) for the number of physical
extensions of length H inside the given lists, including everything
hidden by projection. At this stage we ignore future solver tests
and the lexical lower bound. For the actual path policy the
eligibility test is restored.

Nᵢ(x) counts inputs that produce x at the independent inverse
equation for hidden row d+i. Define

~~~text
Aᵢ = sum over x in Dᵢ of Nᵢ(x)                        for i < k
Oᵢ(x) = sum over v in D[i+k] of C(y[i−p], x, v)       for i < j
C(a,b,v) = number of u with F(a,b,u) = v.
~~~

There are several cheap levels of counting.

~~~text
Z(5)  = product of all |Dᵢ|
Z(p)  = product of Aᵢ for i < k, times product of |Dᵢ| for i ≥ k
Z(10) = R × Aⱼ × sum over x in D₀ of N₀(x) O₀(x)
Z(11) = R × sum over x in D₀ of W(x).
~~~

W is the two-neighbor weight derived in [the earlier note](WEIGHTS.md#two-neighbors-suffice-at-3c8).
At 3c/8, j = 2 and R = Σ over z in D₁ of N₁(z) O₁(z),
the count on the edge 1 → 4. At 4c/9, j = 1 and R = A₂ A₃,
the independent counts at slots 2 and 3. At H = 10 the component
through zero still has a free inverse factor N₀. Adding the
eleventh row connects j to zero and replaces N₀ by the incoming
count from j. The components outside this path supply R at both
lengths. This is why we could ignore R within one choice list and
why it must be restored across unrelated jobs.

Every count includes the same reflection and dead exterior as the
underlying equation. Z measures the literal possibilities under the
current domains, which may encode restrictions learned earlier.
Even when Z is large there need not be a complete extension.

### Other quantities available in the same calculation

Write Pₜ(x) = Wₜ(x) / ΣWₜ for the next-row distribution at cut t
and Vₜ = log₂ Zₜ(11). For a disclosed choice xₜ define
Sₜ = −log₂ Pₜ(xₜ). Then

~~~text
log₂ Zₜ(11 with first row xₜ) = Vₜ − Sₜ
Gₜ = Vₜ₊₁ − Vₜ + Sₜ.
~~~

Drop the last symbol of a child word and prepend xₜ. The result
is counted among those parent extensions. The retained old lists
can only narrow in this transition. Each parent extension can
supply at most 2ʷ such child words. Thus Gₜ is at most w, can be
negative and measures log growth per compatible parent extension.
It includes any pruning performed on the way. The sum over a path
of length n telescopes to Vₙ − V₀ + ΣSₜ. No independence assumption
is needed.

Other candidates were the entropy of P, the log ratio Z(11)/Z(10)
for one more row without moving the cut, and the gain
log₂ |D₀| − Sₜ relative to choosing uniformly from the list. A
positive gain means that the local distribution favors this
particular letter more than the uniform distribution does.

## Choosing between jobs

The [counting program](mass_archive.cpp) reads the first payload of
each distinct literal tip. The [bound reader](disclosed.hpp) checks
the block coordinates and domain values against the archive. Omit
the final bound symbol, which may be untried. Follow the first 24
remaining rows or as many as were disclosed, always using those
stored values and the Scaled join. No other path is advanced. Check
the physical equation, membership and continued support at each
decision. The scores compare the disclosed value against **all**
the values in the arriving list. Using its own lexical restriction
to score it would favor the chosen trajectory by construction.

| Series | Distinct tips | Disclosed steps used | Fewer than 24 | Unexpected stops |
|---|---:|---:|---:|---:|
| E20 | 8,607,433 | 201,769,784 | 644,261 | 0 |
| O21 | 205,390 | 4,800,678 | 17,617 | 0 |
| O25 | 3,389,949 | 10,416,250 | 2,956,893 | 0 |

The odd widths use [three counting tables](mass_segments.hpp).
The two ends each cover five output cells, leaving one middle
cell at width 11 or three at width 13. At width 15 use ends of
six and a middle of three. Each middle entry is a four by four
matrix of counts indexed by the two input overlap pairs. At gap
one those pairs share a bit. Iterating the actual middle input
makes incompatible entries zero. Contract the two end vectors
against the matrix. The outermost end also checks for a birth
in the halo.

For each of the three archives the counter agreed on 32,768 test
triples with both [cellwise dynamic programming](transducer.hpp)
and the ordinary inverse enumerator. The [ship test](mass_rows.cpp)
also compares the 15-bit result with its separate path computation
on Life odd 29. [Run totals](../search-results/representation/mass_archive.csv)

### Ranking one roster

Follow the [earlier comparison](APPROX.md#a-small-signal-with-a-physical-interpretation).
Rank within the same series and exact depth among cohorts of at
least 5,000 tips before filtering by disclosure length. Give ties
proportional credit. In the first table restrict to tips with
at least 24 disclosed steps. Pool cohorts with positive labels.
A positive requires a saved tip at least 64 rows later with this
exact prefix. The entries are percentages of positives captured
in the highest tenth of the scores.

| Score | E20 | O21 | O25 |
|---|---:|---:|---:|
| Tips compared | 6,125,411 | 121,360 | 420,234 |
| Positives | 16,539 | 830 | 401 |
| Initial list product | 32.71% | 29.64% | 30.42% |
| Initial Z(11) | 45.28% | 38.31% | 32.67% |
| Mean log physical inverse count | 53.55% | 46.39% | 44.64% |
| Mean log Z(5) | 52.35% | 48.19% | 43.39% |
| Mean log Z(p) | 57.22% | 51.08% | 50.12% |
| Mean log Z(11) | **58.20%** | **53.86%** | **50.12%** |
| Probability of the disclosed path | 2.44% | 2.53% | 5.49% |
| Mean G | 14.66% | 17.83% | 12.22% |
| Mean entropy of P | 34.80% | 30.72% | 30.92% |
| Mean log ratio Z(11)/Z(10) | 12.45% | 14.22% | 8.23% |

Give each distinct (depth, ancestor 64 rows earlier) with a positive
one vote split among those positives. The mean log Z(11) scores
53.23%, 45.36% and 66.58%, against the inverse count's 42.86%,
32.27% and 65.65%. There are 4,332, 322 and only **six** such
groups. The O25 result depends strongly on the shared early tree.

With only the first eight steps, on tips disclosing at least eight,
mean log Z(11) captures 53.83%, 47.79% and 39.40%. The cheaper
Z(p) captures 49.19%, 43.13% and 38.90%. For fewer than eight
disclosed rows, ranking by initial Z(11) captures 46.12%, 44.83%
and 75.81% against 26.54%, 27.59% and 68.70% for the list product.
In O21 that last test has just 29 positives.

[Ranking code](motion.py) · [All scores by depth](../search-results/representation/motion.csv)

The table uses `volume` for initial log Z(11), `first` for log Z(p),
`rate` for the log ratio and `entropy` for the entropy of P. A
`_mean` suffix uses the average across decisions. `lists_mean`
uses Z(5), `projected` the size of D₀ only and `inverse` the earlier
physical inverse count. `last` uses Z(11) at the cut after the
path. `probability` ranks by −ΣS, `surprise` by ΣS, `lift` by the
gain and `growth` by ΣG. Sums and means give the same order here
within each fixed-length group. Log scores use units of 1/4,096
bit per step except the previous inverse score at 1/64 bit.

## Retaining a route inside each job

Take **every** tip with a recorded descendant 64 or more rows later,
including small rosters. For each such tip use the first stored
payload again. Trace its actual descendants through 8, 16 or 24
rows in the union tree. At every step verify that a recorded choice
is available under the inherited lists, the inclusive lexical bound
and the Scaled join. No qualifying path was before the saved bound
or failed a check. Only children already in the archive are followed.

This time the lower bound is applied before distributing the
[integer budget](WEIGHTS.md#a-bounded-first-pass-that-can-be-resumed).
Score **every** eligible option at the parent. Actual descendants
serve only as labels. At b = 10, keep a path when its integer share
is at least 1/1,024 of the original budget. This implies at most
1,024 attempted choices per generation depth per job. Count each
original tip once if any eligible route survives.

| Series | Length | Tips tested | Stored hint matches | Equal | W | W² | W renewed every eight |
|---|---:|---:|---:|---:|---:|---:|---:|
| E20 | 8 | 18,242 | 6,227 | 9,890 | **17,079** | 15,542 | 17,079 |
| E20 | 16 | 18,242 | 2,717 | 2,697 | 9,401 | 8,918 | 16,107 |
| E20 | 24 | 18,242 | 984 | 592 | 2,858 | 3,398 | 15,202 |
| O21 | 8 | 912 | 328 | 490 | **844** | 773 | 844 |
| O21 | 16 | 912 | 148 | 131 | 440 | 405 | 786 |
| O21 | 24 | 912 | 52 | 26 | 117 | 130 | 741 |
| O25 | 8 | 1,812 | 210 | 89 | **1,029** | 889 | 1,029 |
| O25 | 16 | 1,812 | 115 | 32 | 342 | 392 | 903 |
| O25 | 24 | 1,812 | 35 | 3 | 83 | 124 | 835 |

A match requires enough disclosed rows and **exact equality** with
one of those recorded routes. At eight rows there are 17,436, 881
and 401 sufficiently long hints. Most E20 and O21 successes could
not have been obtained just by following the hint. A test retaining
only the hint would be much cheaper. In O25 almost all the short
hints belonged to early cuts. Of 1,411 positive tips with fewer
than eight disclosed steps, W keeps 668 at length eight. Of 401
with at least 24 disclosed, W keeps 361.

There are 21,475 distinct E20 eight-row extensions at these tips
with a later witness. W retains 19,414. Weighting the original tips
equally within each contributing 64-row ancestor group, W keeps
a route for 95.29%, 94.88% and 59.22% of the E20, O21 and O25
groups' weight. Their group counts are 4,609, 343 and 16.

**Renewing changes the cost bound.** The last column gives each
eight-row survivor a full fresh budget. With Q = 1,024 this can
permit Q³ prefixes at 24 rows. It needs an outer memory policy.
Even in the unrenewed columns equal shares and W can visit very
different numbers of prefixes under the same upper bound.

[Traversal](descendant.cpp) · [Coverage by tip](../search-results/representation/descendant.csv)

`equal_all` and `count_all` normalize before applying the lexical
bound. These still use the actual incoming lists. In E20 they keep
8,559 and 16,760 tips at length eight. `equal`, `count` and
`square` are the three ordinary policies after respecting the bound.
`blocks` and `steep` renew W and W² every eight. `selected` counts
original tips, `kept` counts qualifying prefixes through those tips
and `overlap` counts tips both selected and having a matching hint.
The witness for selection and for the hint may differ.

## Following a particular descendant across multiple cuts

It is easy to overstate coverage by letting a tip survive whenever
**some** route is available, then crediting every child of that tip.
Instead, mark every 24-row path in the previous test. Remember the
thresholds needed at rows 8, 16 and 24 on the path itself. Propagate
the most recent mark down each literal edge to the next recorded
tip. Independently check the owner of the mark against the nearest
archived ancestor from the [lineage analysis](LINEAGE.md).

E20 and O21 have successive antichains more than 64 rows apart.
This process identifies 30,611 and 1,761 distinct 24-row routes
across all their transitions. O25 has overlapping bands and much
shorter gaps. It is excluded from this calculation.

Starting from a final tip, take the maximum necessary budget
exponent on its own route across all preceding bands. Charge a
fresh budget to every earlier job. This filters the first few rows
of each transition and assumes **everything else in the gap is
available**. At b = 10 the following counts result.

| Pass repeated at each cut | E20 tips of 1,984,517 | E20 ship prefix | O21 tips of 72,666 |
|---|---:|---|---:|
| Stored hint alone, eight rows | 0 | No | 12,100 |
| Equal shares, eight rows | 0 | No | 16,252 |
| W, eight rows | **1,306,984** | Yes | **66,918** |
| W², eight rows | 707 | No | 57,101 |
| W, sixteen rows | 0 | No | 16,640 |
| W, 24 rows | 0 | No | 8,243 |
| W on three blocks of eight | 696,399 | Yes | 58,367 |

The known ship's seven eight-row routes require b of 6, 7, **10**,
9, 5, 2 and 5 with W. With W² they need 5, 8, **12**, 7, 3, 2
and 5. The first loss is in the band beginning at 826. That cut
has just three ancestors of the final roster. One of them supplies
1,983,792 of its 1,984,517 tips.

[Routes](../search-results/representation/routes.csv) gives the
counts going **backwards** from the final band. `children` is the
next roster, `routes24` counts distinct 24-row paths into it and
`selected` counts members passing this single transition.
`through` is the number of **final** tips passing this transition
and every later one. `ref_step` and `ref_total` are the exponents
needed locally and cumulatively by the reference path. A value
of 25 includes every exponent above 24 and zero integer shares.

### Applying both decisions

Now retain up to 20% of each original E20 roster, refilling from
eligible jobs as in [the first repeated test](LINEAGE.md#two-repeated-decisions).
The second column leaves all paths open within each chosen job.
The third also requires its first eight rows to pass W at b = 10.
The fourth uses the renewed test on 24 rows. The table counts
accessible final tips. One shared repeatable tie order is used.

| Priority for jobs | All paths | Eight rows | Three blocks of eight | Ship in the three tests |
|---|---:|---:|---:|---|
| Initial list product | 860,818 | 838,376 | 317,418 | No |
| Earlier inverse score | 1,391,807 | 919,756 | 377,882 | No |
| Initial Z(11) | 1,336,969 | 877,085 | 351,323 | No |
| Mean log Z(5) | 725 | 725 | 11 | No |
| Mean log Z(p) | 781,434 | 190,286 | 52,403 | No |
| Mean log Z(11), first eight | 764,011 | 183,335 | 52,376 | No |
| Mean log Z(11), up to 24 | 809,960 | 190,271 | 52,407 | No |
| Best inverse score in a family 16 back | **1,442,377** | **1,063,771** | **597,071** | Yes |
| Best mean log Z(11) in a family 16 back | 714 | 714 | 0 | No |

The comparison of rankings at fixed disclosure used all 24 steps.
For repeated selection allow the available 8 to 24 steps and
normalize scores to midranks within depth. Rank shorter hints by
the corresponding initial count. The earlier inverse score uses
its original product fallback. Whole sibling families must fit.
The total number of selected jobs can vary because some rosters
have too few eligible jobs. For example, the first two rows of
the eight-row test each use 1,324,580 jobs. Mean log Z(5) uses
only 300,419 and mean log Z(11) uses 1,194,037.

At 10% with refill and paths open, initial Z(11) reaches 1,159,302
tips. Mean log Z(11) reaches just 714. The known ship starts in
the top 3.90% by initial Z(11) but needs 18.86% by mean log Z(11).
Later the former needs 86.56% in the original band beginning at
1,514, while the latter needs 57.00% at 1,370. Thus a score can
capture a large number of long survivors and still miss one
irreplaceable early ancestor.

[Controller comparison](passage.py) · [Initial ranks](../search-results/representation/nominate.csv) ·
[All 567 joint tests](../search-results/representation/passage.csv)

I would first try the conditional weights inside a small number of
prolific jobs. For comparing jobs, a count measured along an existing
trajectory is useful evidence of possible activity. Its cost and
its sensitivity to early bottlenecks make it a poor sole basis
for allocating the queue. Preserve the original job and a fair turn
for the remainder. The [interval experiment](GRID.md) measures a
way to reach additional paths within the same prefix limit.
The [cost of the remaining suffix](TURNS.md) explains why a
separate limit on work per survivor is still important.
